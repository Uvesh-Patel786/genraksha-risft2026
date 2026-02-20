# 🧬 PharmaGuard — Pharmacogenomic Risk Prediction System

> **RIFT 2026 Hackathon Submission** | Pharmacogenomics / Explainable AI Track

---

## 🌐 Live Demo
**[https://pharma-guard.vercel.app](https://pharma-guard.vercel.app)** *(Deploy and update this URL)*

## 🎥 LinkedIn Video
**[Watch Demo on LinkedIn](#)** *(Post video and update this link)*
`#RIFT2026 #PharmaGuard #Pharmacogenomics #AIinHealthcare`

---

## 🎯 Problem Statement

Adverse drug reactions kill **100,000+ Americans annually** — many preventable through pharmacogenomic testing. PharmaGuard analyzes patient VCF files against a CPIC-aligned knowledge base, predicts personalized drug risks, and generates LLM-powered clinical explanations in under 3 seconds.

---

## ⚡ Features

- **VCF File Parsing** — Full VCFv4.2 support with INFO tag extraction (GENE, STAR, RS)
- **6 Critical Genes** — CYP2D6, CYP2C19, CYP2C9, SLCO1B1, TPMT, DPYD
- **Risk Classification** — Safe · Adjust Dosage · Toxic · Ineffective · Unknown
- **Diplotype/Phenotype Engine** — Star allele activity scoring with CPIC-aligned logic
- **LLM Explanations** — Claude AI-generated clinical narratives with variant citations
- **Exact JSON Schema** — Full compliance with hackathon output specification
- **Biopunk UI** — Animated, never-before-seen interface with floating gene chips, DNA loaders, and holographic panels

---

## 🏗️ Architecture

```
┌─────────────────────────────────────────────────────┐
│                  PharmaGuard System                  │
├──────────────┬──────────────────────────────────────┤
│   Frontend   │  HTML/CSS/JS · Biopunk Aesthetic      │
│              │  Drag-drop VCF · Drug Selector        │
│              │  Animated Results · JSON Viewer       │
├──────────────┼──────────────────────────────────────┤
│   Backend    │  Flask REST API                       │
│              ├──────────────────────────────────────┤
│              │  vcf_parser.py                        │
│              │  → VCFv4.2 parsing, variant extraction│
│              │  → Gene/star allele mapping           │
│              ├──────────────────────────────────────┤
│              │  pharma_engine.py                     │
│              │  → Diplotype inference                │
│              │  → Phenotype classification (CPIC)   │
│              │  → Risk scoring + dosing recs        │
│              │  → Anthropic Claude API (LLM)        │
└──────────────┴──────────────────────────────────────┘
```

---

## 🛠️ Tech Stack

| Layer | Technology |
|---|---|
| Frontend | HTML5, CSS3 (custom animations), Vanilla JS |
| Backend | Python 3.11+, Flask 3.0, Flask-CORS |
| LLM | Anthropic Claude claude-sonnet-4-20250514 |
| Deployment | Render / Railway / Vercel (static) |
| Guidelines | CPIC 2024, PharmGKB |

---

## 🚀 Installation & Setup

### Prerequisites
- Python 3.11+
- Anthropic API key

### Local Development

```bash
# 1. Clone the repository
git clone https://github.com/yourusername/pharma-guard.git
cd pharma-guard

# 2. Set up backend
cd backend
python -m venv venv
source venv/bin/activate  # Windows: venv\Scripts\activate
pip install -r requirements.txt

# 3. Configure environment
cp ../.env.example .env
# Edit .env and add your ANTHROPIC_API_KEY

# 4. Run the server
python app.py
# Server runs at http://localhost:5000
```

### Docker (optional)
```bash
docker build -t pharma-guard .
docker run -p 5000:5000 -e ANTHROPIC_API_KEY=your_key pharma-guard
```

---

## 📡 API Documentation

### `POST /api/analyze`

Analyzes patient VCF data for pharmacogenomic risk.

**Request (multipart/form-data):**
```
vcf_file: <.vcf file>          # VCFv4.2 file (max 5MB)
drugs: CODEINE                  # Drug name (repeatable for multiple)
```

**Response (200 OK):**
```json
{
  "patient_id": "PATIENT_XXX",
  "drug": "CODEINE",
  "timestamp": "2026-02-19T10:30:00Z",
  "risk_assessment": {
    "risk_label": "Toxic",
    "confidence_score": 0.95,
    "severity": "critical"
  },
  "pharmacogenomic_profile": {
    "primary_gene": "CYP2D6",
    "diplotype": "*4/*4",
    "phenotype": "PM",
    "activity_score": 0.0,
    "detected_variants": [
      {
        "rsid": "rs3892097",
        "gene": "CYP2D6",
        "star_allele": "*4",
        "clinical_significance": "high",
        "molecular_effect": "Loss of function"
      }
    ]
  },
  "clinical_recommendation": {
    "recommendation": "CONTRAINDICATED...",
    "dose_adjustment": "Avoid codeine. Use morphine...",
    "alternative_drugs": "Morphine, hydromorphone",
    "cpic_guideline": "CPIC Guideline for CODEINE and CYP2D6",
    "monitoring": "URGENT: Do not dispense without prescriber review."
  },
  "llm_generated_explanation": {
    "summary": "...",
    "mechanism": "...",
    "variant_impact": "...",
    "clinical_context": "...",
    "patient_counseling": "..."
  },
  "quality_metrics": {
    "vcf_parsing_success": true,
    "variants_detected": 2,
    "gene_coverage": "CYP2D6 (2 variants)",
    "cpic_guideline_version": "2024.11",
    "llm_model": "claude-sonnet-4-20250514",
    "phenotype_confidence": "2 pharmacogenomic variant(s) detected and classified."
  }
}
```

### `GET /api/health`
Health check endpoint.

### `GET /api/drugs`
Returns list of supported drugs.

---

## 🧬 Supported Genes & Drugs

| Gene | Drug(s) | Risk Phenotypes |
|---|---|---|
| CYP2D6 | Codeine | PM→Ineffective, URM→Toxic, IM→Adjust, NM→Safe |
| CYP2C19 | Clopidogrel | PM→Ineffective, IM→Adjust, NM→Safe |
| CYP2C9 | Warfarin | PM→Adjust(High), IM→Adjust(Moderate), NM→Safe |
| SLCO1B1 | Simvastatin | Poor→Toxic, Decreased→Adjust, Normal→Safe |
| TPMT | Azathioprine | PM→Toxic(Critical), IM→Adjust, NM→Safe |
| DPYD | Fluorouracil | PM→Toxic(Critical), IM→Adjust, NM→Safe |

---

## 📁 Sample VCF Files

Located in `/sample_vcfs/`:
- `PM_CYP2D6_test.vcf` — Poor Metabolizer (rs3892097, rs1065852)
- `NM_CYP2D6_test.vcf` — Normal Metabolizer (wildtype)
- `URM_CYP2D6_test.vcf` — Ultra-rapid Metabolizer (duplication)

---

## 🚢 Deployment (Render)

1. Push to GitHub
2. Create new Web Service on [render.com](https://render.com)
3. Set Build Command: `pip install -r backend/requirements.txt`
4. Set Start Command: `gunicorn --chdir backend app:app`
5. Add environment variable: `ANTHROPIC_API_KEY`
6. Deploy!

---

## 👥 Team

| Name | Role |
|---|---|
| Your Name | Full-stack Development, Algorithm Design |

---

## 📄 License
MIT License — RIFT 2026 Hackathon Submission

---

*"May your algorithms save lives." — RIFT 2026 Organizing Team*
