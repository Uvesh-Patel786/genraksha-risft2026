"""
PharmaEngine — Pharmacogenomic Risk Prediction Engine
Implements CPIC guideline-aligned diplotype/phenotype classification
and generates LLM-powered clinical explanations via Anthropic Claude API.
"""

import os
import uuid
import json
import re
from datetime import datetime, timezone
from typing import Dict, List, Optional, Tuple
from vcf_parser import VCFResult, Variant, get_star_alleles_for_gene

try:
    import anthropic
    ANTHROPIC_AVAILABLE = True
except ImportError:
    ANTHROPIC_AVAILABLE = False


# ─── CPIC PHENOTYPE DATABASE ──────────────────────────────────────────────────
# Maps (gene, star_allele) → activity value
STAR_ALLELE_ACTIVITY: Dict[str, Dict[str, float]] = {
    'CYP2D6': {
        '*1': 1.0,  '*2': 1.0, '*2A': 1.0, '*35': 1.0,
        '*3': 0.0,  '*4': 0.0, '*4N': 0.0, '*5': 0.0,
        '*6': 0.0,  '*7': 0.0, '*8': 0.0,  '*11': 0.0,
        '*10': 0.5, '*17': 0.5, '*29': 0.5, '*41': 0.5,
        '*1xN': 2.0, '*2xN': 2.0, '*35xN': 2.0,  # duplications
    },
    'CYP2C19': {
        '*1': 1.0, '*17': 1.5,
        '*2': 0.0, '*3': 0.0, '*4': 0.0, '*5': 0.0,
        '*6': 0.0, '*7': 0.0, '*8': 0.0,
    },
    'CYP2C9': {
        '*1': 1.0,
        '*2': 0.5, '*3': 0.0, '*4': 0.0, '*5': 0.0,
        '*6': 0.0, '*11': 0.0, '*13': 0.0,
    },
    'SLCO1B1': {
        '*1a': 1.0, '*1b': 1.0, '*14': 1.0,
        '*5': 0.5, '*15': 0.5, '*17': 0.5,
    },
    'TPMT': {
        '*1': 1.0,
        '*2': 0.0, '*3A': 0.0, '*3B': 0.0, '*3C': 0.0,
        '*4': 0.0,
    },
    'DPYD': {
        '*1': 1.0,
        '*2A': 0.0, '*13': 0.0, 'c.2846A>T': 0.5, 'HapB3': 0.5,
    },
}

# Phenotype classification based on activity score
def classify_phenotype(gene: str, allele1: str, allele2: str) -> Tuple[str, float]:
    """Return (phenotype_code, activity_score)."""
    db = STAR_ALLELE_ACTIVITY.get(gene, {})
    a1 = db.get(allele1, 1.0)
    a2 = db.get(allele2, 1.0)
    score = a1 + a2

    if gene == 'SLCO1B1':
        # SLCO1B1 uses different classification
        if score >= 2.0: return ('Normal Function', score)
        if score == 1.0: return ('Decreased Function', score)
        return ('Poor Function', score)

    if gene in ('TPMT', 'DPYD'):
        if score >= 2.0: return ('NM', score)  # Normal Metabolizer
        if score == 1.0: return ('IM', score)  # Intermediate
        return ('PM', score)                    # Poor

    # CYP genes
    if score == 0.0: return ('PM', score)       # Poor Metabolizer
    if score < 1.0:  return ('IM', score)       # Intermediate
    if score < 2.0:  return ('NM', score)       # Normal
    if score < 3.0:  return ('NM', score)       # Normal (borderline)
    return ('URM', score)                       # Ultra-rapid


# ─── CPIC DRUG-GENE MATRIX ────────────────────────────────────────────────────
# Structure: drug → {gene → {phenotype → (risk_label, severity, recommendation)}}
CPIC_MATRIX: Dict[str, Dict] = {
    'CODEINE': {
        'primary_gene': 'CYP2D6',
        'phenotype_risks': {
            'PM':  ('Ineffective', 'moderate', 'Codeine is ineffective for pain relief. CYP2D6 is responsible for converting codeine to morphine; poor metabolizers cannot activate the drug. Use alternative opioids such as morphine or hydromorphone at standard doses.'),
            'IM':  ('Adjust Dosage', 'low', 'Reduced conversion of codeine to morphine expected. Consider alternative analgesics or use with enhanced monitoring. If codeine is used, consider lower dose.'),
            'NM':  ('Safe', 'none', 'Standard codeine dosing is appropriate. Normal CYP2D6 activity ensures effective conversion to morphine.'),
            'URM': ('Toxic', 'critical', 'CONTRAINDICATED. Ultra-rapid metabolizers convert codeine to morphine at dangerously accelerated rates, causing life-threatening opioid toxicity, respiratory depression, and death. Do NOT use codeine.'),
        }
    },
    'WARFARIN': {
        'primary_gene': 'CYP2C9',
        'secondary_gene': 'VKORC1',
        'phenotype_risks': {
            'PM':  ('Adjust Dosage', 'high', 'Significantly reduced warfarin dose required (~40-50% reduction). CYP2C9 poor metabolizers have markedly reduced warfarin clearance, dramatically increasing bleeding risk. Use alternative anticoagulant or implement CPIC-guided dosing with frequent INR monitoring.'),
            'IM':  ('Adjust Dosage', 'moderate', 'Reduced warfarin dose required (~25% reduction from standard). Increased bleeding risk due to impaired CYP2C9-mediated S-warfarin metabolism. More frequent INR monitoring recommended during initiation.'),
            'NM':  ('Safe', 'none', 'Standard warfarin dosing per clinical algorithms. Normal CYP2C9 activity. VKORC1 and CYP4F2 genotypes should also be considered in initial dosing.'),
        }
    },
    'CLOPIDOGREL': {
        'primary_gene': 'CYP2C19',
        'phenotype_risks': {
            'PM':  ('Ineffective', 'high', 'AVOID CLOPIDOGREL. CYP2C19 poor metabolizers cannot adequately convert clopidogrel to its active metabolite, resulting in markedly reduced platelet inhibition and increased risk of major adverse cardiovascular events (MACE). Prescribe prasugrel or ticagrelor per CPIC guidelines.'),
            'IM':  ('Adjust Dosage', 'moderate', 'Reduced platelet inhibition expected. Consider alternative antiplatelet agent (prasugrel or ticagrelor) especially in high-risk patients (ACS, PCI). Enhanced monitoring recommended.'),
            'NM':  ('Safe', 'none', 'Standard clopidogrel dosing is appropriate. Normal CYP2C19 activity ensures adequate activation of clopidogrel to its active thiol metabolite.'),
            'URM': ('Adjust Dosage', 'low', 'Potentially increased clopidogrel active metabolite exposure. Risk of bleeding may be slightly elevated. Standard dosing with clinical monitoring.'),
        }
    },
    'SIMVASTATIN': {
        'primary_gene': 'SLCO1B1',
        'phenotype_risks': {
            'Normal Function':    ('Safe', 'none', 'Standard simvastatin dosing is appropriate. Normal SLCO1B1 function ensures adequate hepatic uptake. Doses up to 40mg/day are generally well tolerated.'),
            'Decreased Function': ('Adjust Dosage', 'moderate', 'Increased simvastatin plasma exposure due to impaired SLCO1B1-mediated hepatic uptake. Risk of simvastatin-induced myopathy is elevated. Limit simvastatin dose to 20mg/day or switch to an alternative statin (pravastatin, rosuvastatin, fluvastatin).'),
            'Poor Function':      ('Toxic', 'high', 'HIGH RISK of simvastatin-induced myopathy including rhabdomyolysis. SLCO1B1 markedly reduced function leads to dramatically elevated simvastatin acid plasma levels. Prescribe an alternative statin (pravastatin or rosuvastatin) at the lowest effective dose.'),
        }
    },
    'AZATHIOPRINE': {
        'primary_gene': 'TPMT',
        'secondary_gene': 'NUDT15',
        'phenotype_risks': {
            'PM':  ('Toxic', 'critical', 'CONTRAINDICATED at standard doses. TPMT poor metabolizers have severely impaired thiopurine methylation, leading to accumulation of cytotoxic thioguanine nucleotides. Life-threatening myelosuppression is highly likely. Use ≤10% of standard dose with frequent CBC monitoring, or switch to alternative immunosuppressant.'),
            'IM':  ('Adjust Dosage', 'high', 'Reduce azathioprine dose by 30-70% from standard dose. Increased risk of thiopurine-related myelosuppression. CBC monitoring every 2 weeks for the first 3 months, then monthly.'),
            'NM':  ('Safe', 'none', 'Standard azathioprine dosing is appropriate. Normal TPMT activity prevents accumulation of toxic thioguanine nucleotides. Routine CBC monitoring as per standard of care.'),
        }
    },
    'FLUOROURACIL': {
        'primary_gene': 'DPYD',
        'phenotype_risks': {
            'PM':  ('Toxic', 'critical', 'CONTRAINDICATED. DPYD poor metabolizers cannot adequately catabolize fluorouracil, leading to severe and potentially fatal toxicity including myelosuppression, mucositis, hand-foot syndrome, and neurotoxicity. Consider alternative chemotherapy or reduce dose by ≥50% with DPD phenotyping confirmation.'),
            'IM':  ('Adjust Dosage', 'high', 'Reduce fluorouracil starting dose by 25-50%. DPYD intermediate metabolizers have reduced DPD enzyme activity, increasing risk of severe toxicity. Careful dose titration with toxicity monitoring is essential.'),
            'NM':  ('Safe', 'none', 'Standard fluorouracil dosing is appropriate. Normal DPYD function ensures adequate catabolism of fluorouracil (>80% metabolized by DPD). Standard toxicity monitoring.'),
        }
    }
}

# RSID → clinical significance mapping
VARIANT_SIGNIFICANCE: Dict[str, Dict] = {
    'rs3892097':  {'gene': 'CYP2D6', 'star': '*4',  'significance': 'high',     'effect': 'Loss of function'},
    'rs1065852':  {'gene': 'CYP2D6', 'star': '*4',  'significance': 'high',     'effect': 'Splicing defect'},
    'rs28371706': {'gene': 'CYP2D6', 'star': '*35', 'significance': 'moderate', 'effect': 'Increased activity'},
    'rs5030655':  {'gene': 'CYP2D6', 'star': '*6',  'significance': 'high',     'effect': 'Frameshift null'},
    'rs4244285':  {'gene': 'CYP2C19', 'star': '*2', 'significance': 'high',     'effect': 'Loss of function'},
    'rs4986893':  {'gene': 'CYP2C19', 'star': '*3', 'significance': 'high',     'effect': 'Loss of function'},
    'rs12248560': {'gene': 'CYP2C19', 'star': '*17','significance': 'moderate', 'effect': 'Gain of function'},
    'rs1799853':  {'gene': 'CYP2C9',  'star': '*2', 'significance': 'moderate', 'effect': 'Reduced activity'},
    'rs1057910':  {'gene': 'CYP2C9',  'star': '*3', 'significance': 'high',     'effect': 'Severely reduced activity'},
    'rs4149056':  {'gene': 'SLCO1B1', 'star': '*5', 'significance': 'high',     'effect': 'Reduced hepatic uptake'},
    'rs2306283':  {'gene': 'SLCO1B1', 'star': '*1b','significance': 'low',      'effect': 'Minor haplotype'},
    'rs1800460':  {'gene': 'TPMT',    'star': '*3B','significance': 'high',     'effect': 'Loss of function'},
    'rs1800462':  {'gene': 'TPMT',    'star': '*2', 'significance': 'high',     'effect': 'Loss of function'},
    'rs1800584':  {'gene': 'TPMT',    'star': '*3A','significance': 'high',     'effect': 'Loss of function'},
    'rs3918290':  {'gene': 'DPYD',    'star': '*2A','significance': 'high',     'effect': 'Complete DPD deficiency'},
    'rs55886062': {'gene': 'DPYD',    'star': '*13','significance': 'high',     'effect': 'Complete DPD deficiency'},
    'rs67376798': {'gene': 'DPYD',    'star': None, 'significance': 'moderate', 'effect': 'Reduced DPD activity'},
}


class PharmaEngine:
    def __init__(self):
        api_key = os.environ.get('ANTHROPIC_API_KEY')
        self.client = anthropic.Anthropic(api_key=api_key) if ANTHROPIC_AVAILABLE and api_key else None
        self.llm_model = 'claude-sonnet-4-20250514' if self.client else 'unavailable'

    def analyze(self, vcf_result: VCFResult, drug: str) -> Dict:
        """Full pharmacogenomic analysis pipeline for a drug."""
        drug = drug.upper().strip()
        if drug not in CPIC_MATRIX:
            return self._unknown_drug_result(vcf_result, drug)

        config = CPIC_MATRIX[drug]
        primary_gene = config['primary_gene']
        secondary_gene = config.get('secondary_gene')

        # ── Diplotype inference ───────────────────────────────────────────────
        detected_variants = self._get_detected_variants(vcf_result, primary_gene)
        diplotype, allele1, allele2 = self._infer_diplotype(vcf_result, primary_gene, detected_variants)
        phenotype, activity_score = classify_phenotype(primary_gene, allele1, allele2)

        # ── Risk classification ───────────────────────────────────────────────
        risks = config['phenotype_risks']
        risk_label, severity, base_recommendation = risks.get(phenotype, risks.get('NM', ('Unknown', 'none', 'Consult clinical pharmacist.')))

        confidence = self._compute_confidence(detected_variants, vcf_result)

        # ── LLM explanation ───────────────────────────────────────────────────
        llm_explanation = self._generate_llm_explanation(
            drug=drug,
            gene=primary_gene,
            diplotype=diplotype,
            phenotype=phenotype,
            risk_label=risk_label,
            severity=severity,
            detected_variants=detected_variants,
            activity_score=activity_score,
        )

        # ── Build output ──────────────────────────────────────────────────────
        patient_id = vcf_result.sample_id
        if not patient_id.startswith('PATIENT_'):
            patient_id = f'PATIENT_{patient_id[:8].upper()}'

        return {
            'patient_id': patient_id,
            'drug': drug,
            'timestamp': datetime.now(timezone.utc).isoformat(),
            'risk_assessment': {
                'risk_label': risk_label,
                'confidence_score': round(confidence, 3),
                'severity': severity,
            },
            'pharmacogenomic_profile': {
                'primary_gene': primary_gene,
                'diplotype': diplotype,
                'phenotype': phenotype,
                'activity_score': round(activity_score, 1),
                'detected_variants': self._format_variants(detected_variants),
            },
            'clinical_recommendation': {
                'recommendation': base_recommendation,
                'dose_adjustment': self._get_dose_adjustment(phenotype, drug),
                'alternative_drugs': self._get_alternatives(drug, phenotype),
                'cpic_guideline': f'CPIC Guideline for {drug} and {primary_gene}',
                'monitoring': self._get_monitoring(drug, phenotype, severity),
            },
            'llm_generated_explanation': llm_explanation,
            'quality_metrics': {
                'vcf_parsing_success': vcf_result.parsing_success,
                'variants_detected': len(vcf_result.variants),
                'gene_coverage': f'{primary_gene} ({len(detected_variants)} variants)',
                'cpic_guideline_version': '2024.11',
                'llm_model': self.llm_model,
                'phenotype_confidence': self._phenotype_confidence_note(detected_variants),
            },
        }

    def _get_detected_variants(self, vcf_result: VCFResult, gene: str) -> List[Variant]:
        """Get all variants associated with a specific gene."""
        variants = vcf_result.gene_variants.get(gene, [])
        # Also check by rsid in all variants
        extra = []
        for v in vcf_result.variants:
            if v.gene != gene and v.rsid in VARIANT_SIGNIFICANCE:
                sig = VARIANT_SIGNIFICANCE[v.rsid]
                if sig['gene'] == gene:
                    v.gene = gene
                    v.star_allele = v.star_allele or sig.get('star')
                    extra.append(v)
        return variants + [v for v in extra if v not in variants]

    def _infer_diplotype(self, vcf_result: VCFResult, gene: str, variants: List[Variant]) -> Tuple[str, str, str]:
        """Infer the most likely diplotype from detected variants."""
        # Collect star alleles
        alleles = []
        for v in variants:
            if v.star_allele:
                alleles.append(v.star_allele)
            elif v.rsid in VARIANT_SIGNIFICANCE:
                s = VARIANT_SIGNIFICANCE[v.rsid].get('star')
                if s:
                    alleles.append(s)

        # De-duplicate
        alleles = list(dict.fromkeys(alleles))

        if len(alleles) == 0:
            return ('*1/*1', '*1', '*1')  # Assume normal if no variants
        elif len(alleles) == 1:
            return (f'*1/{alleles[0]}', '*1', alleles[0])
        else:
            a1, a2 = alleles[0], alleles[1]
            return (f'{a1}/{a2}', a1, a2)

    def _compute_confidence(self, detected_variants: List[Variant], vcf_result: VCFResult) -> float:
        """Compute confidence score based on variant quality and coverage."""
        if not vcf_result.parsing_success:
            return 0.3
        if not detected_variants:
            return 0.6  # Assumes wildtype *1/*1 with moderate confidence
        # Higher confidence with known high-significance variants
        sig_scores = []
        for v in detected_variants:
            if v.rsid in VARIANT_SIGNIFICANCE:
                sig = VARIANT_SIGNIFICANCE[v.rsid]['significance']
                sig_scores.append({'high': 0.95, 'moderate': 0.85, 'low': 0.70}.get(sig, 0.75))
        if sig_scores:
            return min(0.97, sum(sig_scores) / len(sig_scores))
        return 0.75

    def _format_variants(self, variants: List[Variant]) -> List[Dict]:
        """Format variants for JSON output."""
        formatted = []
        for v in variants:
            sig_info = VARIANT_SIGNIFICANCE.get(v.rsid, {})
            formatted.append({
                'rsid': v.rsid,
                'gene': v.gene,
                'chrom': v.chrom,
                'pos': v.pos,
                'ref': v.ref,
                'alt': v.alt,
                'star_allele': v.star_allele or sig_info.get('star'),
                'clinical_significance': sig_info.get('significance', 'unknown'),
                'molecular_effect': sig_info.get('effect', 'Unknown'),
            })
        return formatted

    def _get_dose_adjustment(self, phenotype: str, drug: str) -> Optional[str]:
        adjustments = {
            ('PM', 'CODEINE'): 'Avoid codeine. Use morphine 0.1mg/kg IV/PO at standard intervals.',
            ('URM', 'CODEINE'): 'Contraindicated. Zero dose.',
            ('PM', 'WARFARIN'): 'Reduce initial dose by 40-50%. Target INR 2-3 with weekly monitoring.',
            ('IM', 'WARFARIN'): 'Reduce initial dose by 25%. INR monitoring every 3-5 days.',
            ('PM', 'CLOPIDOGREL'): 'Discontinue. Initiate prasugrel 10mg or ticagrelor 90mg BID.',
            ('PM', 'SIMVASTATIN'): 'Contraindicated at >20mg. Switch to pravastatin 40mg or rosuvastatin 10mg.',
            ('Decreased Function', 'SIMVASTATIN'): 'Max simvastatin 20mg/day.',
            ('Poor Function', 'SIMVASTATIN'): 'Switch to alternative statin.',
            ('PM', 'AZATHIOPRINE'): 'Reduce to ≤10% of standard dose with weekly CBC for first month.',
            ('IM', 'AZATHIOPRINE'): 'Reduce dose by 30-70%. CBC every 2 weeks × 3 months.',
            ('PM', 'FLUOROURACIL'): 'Contraindicated or reduce by ≥50% with DPD phenotyping.',
            ('IM', 'FLUOROURACIL'): 'Start at 50% of standard dose. Titrate based on toxicity.',
        }
        return adjustments.get((phenotype, drug))

    def _get_alternatives(self, drug: str, phenotype: str) -> Optional[str]:
        alternatives = {
            ('CODEINE', 'PM'):  'Morphine, hydromorphone, oxycodone (avoid tramadol)',
            ('CODEINE', 'URM'): 'Morphine, hydromorphone (non-CYP2D6-metabolized opioids)',
            ('CLOPIDOGREL', 'PM'):  'Prasugrel, ticagrelor',
            ('CLOPIDOGREL', 'IM'):  'Ticagrelor (preferred in high-risk ACS)',
            ('SIMVASTATIN', 'Poor Function'): 'Pravastatin, rosuvastatin, fluvastatin',
            ('SIMVASTATIN', 'Decreased Function'): 'Pravastatin, fluvastatin',
            ('AZATHIOPRINE', 'PM'):  'Mycophenolate mofetil, cyclosporine',
            ('FLUOROURACIL', 'PM'): 'Capecitabine (use cautiously), raltitrexed',
        }
        return alternatives.get((drug, phenotype))

    def _get_monitoring(self, drug: str, phenotype: str, severity: str) -> str:
        if severity == 'critical':
            return 'URGENT: Do not dispense without prescriber review. Pharmacogenomic counseling recommended.'
        if severity == 'high':
            return 'Frequent laboratory monitoring. Dose adjustment mandatory. Flag for pharmacist review.'
        if severity == 'moderate':
            return 'Enhanced monitoring recommended. Clinical assessment before dispensing.'
        return 'Routine monitoring per standard of care.'

    def _phenotype_confidence_note(self, variants: List[Variant]) -> str:
        if not variants:
            return 'No variants detected; wildtype (*1/*1) assumed. Confirm with comprehensive pharmacogenomic panel.'
        return f'{len(variants)} pharmacogenomic variant(s) detected and classified.'

    def _generate_llm_explanation(self, drug: str, gene: str, diplotype: str, phenotype: str,
                                   risk_label: str, severity: str, detected_variants: List[Variant],
                                   activity_score: float) -> Dict:
        """Generate clinical explanation using Anthropic Claude."""

        variant_descriptions = []
        for v in detected_variants:
            sig = VARIANT_SIGNIFICANCE.get(v.rsid, {})
            variant_descriptions.append(
                f"{v.rsid} ({gene} {v.star_allele or sig.get('star', '?')}): "
                f"{sig.get('effect', 'unknown effect')}, significance: {sig.get('significance', 'unknown')}"
            )

        prompt = f"""You are a clinical pharmacogenomics expert generating a structured explanation for a healthcare provider.

Patient Genomic Analysis:
- Drug: {drug}
- Primary Gene: {gene}
- Diplotype: {diplotype}
- Phenotype: {phenotype}
- Activity Score: {activity_score}
- Risk Label: {risk_label}
- Severity: {severity}
- Detected Variants: {'; '.join(variant_descriptions) if variant_descriptions else 'None (wildtype assumed)'}

Generate a JSON response with EXACTLY these fields:
{{
  "summary": "2-3 sentence clinical summary citing specific variants and explaining the pharmacological mechanism",
  "mechanism": "1-2 sentences explaining the molecular mechanism of how this genotype affects drug metabolism",
  "variant_impact": "Brief description of each detected variant's clinical impact",
  "clinical_context": "Why this genetic finding matters for this specific drug",
  "patient_counseling": "Plain-language explanation suitable for patient education (1-2 sentences)"
}}

Be specific, accurate, and cite the actual rsIDs and star alleles. Response must be valid JSON only."""

        if self.client:
            try:
                response = self.client.messages.create(
                    model='claude-sonnet-4-20250514',
                    max_tokens=800,
                    messages=[{'role': 'user', 'content': prompt}]
                )
                raw = response.content[0].text.strip()
                # Extract JSON
                json_match = re.search(r'\{.*\}', raw, re.DOTALL)
                if json_match:
                    return json.loads(json_match.group())
            except Exception as e:
                pass  # Fall through to static explanation

        # Fallback static explanation
        return self._static_explanation(drug, gene, diplotype, phenotype, risk_label, detected_variants, activity_score)

    def _static_explanation(self, drug, gene, diplotype, phenotype, risk_label, variants, activity_score) -> Dict:
        """High-quality static explanation when LLM is unavailable."""
        var_str = ', '.join([v.rsid for v in variants]) if variants else 'none detected'

        phenotype_descriptions = {
            'PM':  'Poor Metabolizer — minimal or absent enzyme activity',
            'IM':  'Intermediate Metabolizer — reduced enzyme activity',
            'NM':  'Normal Metabolizer — expected enzyme activity',
            'URM': 'Ultra-rapid Metabolizer — markedly increased enzyme activity',
            'Normal Function': 'Normal transporter function',
            'Decreased Function': 'Decreased transporter function',
            'Poor Function': 'Markedly decreased transporter function',
        }

        gene_mechanisms = {
            'CYP2D6':  'CYP2D6 enzyme metabolizes approximately 25% of clinically used drugs and is critical for opioid bioactivation and antidepressant clearance.',
            'CYP2C19': 'CYP2C19 is essential for hepatic first-pass metabolism of clopidogrel, PPIs, and several psychiatric medications.',
            'CYP2C9':  'CYP2C9 metabolizes S-warfarin (the pharmacologically active enantiomer) and numerous NSAIDs, determining their plasma half-life.',
            'SLCO1B1': 'SLCO1B1 encodes the OATP1B1 hepatic uptake transporter responsible for statin clearance from systemic circulation.',
            'TPMT':    'TPMT (thiopurine methyltransferase) catalyzes S-methylation of thiopurine drugs, determining their conversion to toxic thioguanine nucleotides.',
            'DPYD':    'DPYD encodes dihydropyrimidine dehydrogenase (DPD), which catabolizes >80% of fluoropyrimidine chemotherapy in the liver.',
        }

        pheno_desc = phenotype_descriptions.get(phenotype, phenotype)

        return {
            'summary': (
                f'Patient carries diplotype {diplotype} in {gene}, classifying them as a {pheno_desc}. '
                f'Detected variants ({var_str}) produce an enzyme activity score of {activity_score}, '
                f'resulting in a {risk_label} risk classification for {drug} with {severity if (severity := self._get_severity(drug, phenotype)) else "variable"} severity.'
            ),
            'mechanism': gene_mechanisms.get(gene, f'{gene} plays a critical role in the metabolism of {drug}.'),
            'variant_impact': (
                f'Variants detected: {var_str}. '
                + ('These loss-of-function variants reduce or abolish enzymatic activity.' if phenotype == 'PM' else
                   'These variants moderately reduce enzymatic activity.' if phenotype == 'IM' else
                   'These variants confer gain-of-function or normal enzymatic activity.' if phenotype in ('URM', 'NM') else
                   'Clinical impact varies based on variant combination.')
            ),
            'clinical_context': (
                f'The {phenotype} phenotype at {gene} directly impacts the pharmacokinetics of {drug}, '
                f'affecting its efficacy and toxicity profile. This finding requires clinical action.'
            ),
            'patient_counseling': (
                f'Your genetic test shows that your body processes {drug} differently than average. '
                f'Your doctor will use this information to recommend the safest and most effective treatment for you.'
            ),
        }

    def _get_severity(self, drug, phenotype):
        config = CPIC_MATRIX.get(drug, {})
        risks = config.get('phenotype_risks', {})
        result = risks.get(phenotype)
        if result:
            return result[1]
        return 'unknown'

    def _unknown_drug_result(self, vcf_result: VCFResult, drug: str) -> Dict:
        return {
            'patient_id': vcf_result.sample_id,
            'drug': drug,
            'timestamp': datetime.now(timezone.utc).isoformat(),
            'risk_assessment': {
                'risk_label': 'Unknown',
                'confidence_score': 0.0,
                'severity': 'none',
            },
            'pharmacogenomic_profile': {
                'primary_gene': 'Unknown',
                'diplotype': 'Unknown',
                'phenotype': 'Unknown',
                'activity_score': None,
                'detected_variants': [],
            },
            'clinical_recommendation': {
                'recommendation': f'{drug} is not in the current CPIC guideline database. Consult clinical pharmacist for pharmacogenomic guidance.',
                'dose_adjustment': None,
                'alternative_drugs': None,
                'cpic_guideline': 'N/A',
                'monitoring': 'Standard clinical monitoring.',
            },
            'llm_generated_explanation': {
                'summary': f'{drug} does not have an established CPIC pharmacogenomic guideline in this system.',
                'mechanism': 'Unknown',
                'variant_impact': 'Not determined',
                'clinical_context': 'Consult PharmGKB or CPIC.pharmgkb.org for updated guidance.',
                'patient_counseling': 'No pharmacogenomic data available for this medication.',
            },
            'quality_metrics': {
                'vcf_parsing_success': vcf_result.parsing_success,
                'variants_detected': len(vcf_result.variants),
                'gene_coverage': 'N/A',
                'cpic_guideline_version': '2024.11',
                'llm_model': self.llm_model,
                'phenotype_confidence': 'Drug not in database',
            },
        }
