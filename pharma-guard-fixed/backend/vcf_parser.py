"""
VCF Parser — Variant Call Format v4.2 parser for PharmaGuard
Handles standard VCF files with pharmacogenomic INFO tags: GENE, STAR, RS
"""

import re
from dataclasses import dataclass, field
from typing import List, Dict, Optional


@dataclass
class Variant:
    chrom: str
    pos: int
    rsid: str
    ref: str
    alt: str
    qual: str
    filter_status: str
    info: Dict[str, str]
    gene: Optional[str] = None
    star_allele: Optional[str] = None


@dataclass
class VCFResult:
    header_metadata: Dict[str, str]
    variants: List[Variant]
    sample_id: str
    parsing_success: bool
    error: Optional[str] = None
    gene_variants: Dict[str, List[Variant]] = field(default_factory=dict)


PHARMA_GENES = {'CYP2D6', 'CYP2C19', 'CYP2C9', 'SLCO1B1', 'TPMT', 'DPYD'}


def parse_vcf(content: str) -> VCFResult:
    """Parse a VCF file string and return structured VCFResult."""
    lines = content.strip().split('\n')
    header_metadata: Dict[str, str] = {}
    column_headers: List[str] = []
    variants: List[Variant] = []
    sample_id = _extract_sample_id(lines)

    try:
        for line in lines:
            line = line.strip()
            if not line:
                continue

            # Meta-information lines
            if line.startswith('##'):
                _parse_meta(line, header_metadata)
                continue

            # Column header line
            if line.startswith('#CHROM'):
                column_headers = line.lstrip('#').split('\t')
                continue

            # Data lines
            if column_headers:
                variant = _parse_data_line(line, column_headers)
                if variant:
                    variants.append(variant)

        if not variants:
            # If no formal VCF variants found, still return success with empty
            pass

        result = VCFResult(
            header_metadata=header_metadata,
            variants=variants,
            sample_id=sample_id,
            parsing_success=True,
        )
        result.gene_variants = _group_by_gene(variants)
        return result

    except Exception as e:
        return VCFResult(
            header_metadata=header_metadata,
            variants=variants,
            sample_id=sample_id,
            parsing_success=False,
            error=str(e),
        )


def _extract_sample_id(lines: List[str]) -> str:
    """Attempt to extract a sample identifier from VCF metadata or header."""
    for line in lines:
        if line.startswith('##SAMPLE=') or line.startswith('##sample'):
            m = re.search(r'ID=([^,>]+)', line)
            if m:
                return m.group(1)
        if line.startswith('#CHROM'):
            parts = line.split('\t')
            if len(parts) > 9:
                return parts[9].strip()
    return f'PATIENT_{_short_uid()}'


def _short_uid():
    import uuid
    return str(uuid.uuid4())[:8].upper()


def _parse_meta(line: str, meta: Dict[str, str]):
    """Parse ##KEY=VALUE meta lines."""
    without_prefix = line[2:]
    if '=' in without_prefix:
        key, _, value = without_prefix.partition('=')
        meta[key.strip()] = value.strip()


def _parse_data_line(line: str, columns: List[str]) -> Optional[Variant]:
    """Parse a single VCF data line into a Variant object."""
    parts = line.split('\t')
    if len(parts) < 8:
        # Try splitting by spaces as fallback
        parts = line.split()
    if len(parts) < 8:
        return None

    col_map = {col.upper(): i for i, col in enumerate(columns)}

    def get(col, default=''):
        idx = col_map.get(col.upper(), col_map.get(col, -1))
        if idx == -1:
            # Try positional fallback
            positions = {'CHROM': 0, '#CHROM': 0, 'POS': 1, 'ID': 2, 'REF': 3, 'ALT': 4, 'QUAL': 5, 'FILTER': 6, 'INFO': 7}
            idx = positions.get(col.upper(), -1)
        if idx >= 0 and idx < len(parts):
            return parts[idx]
        return default

    info_str = get('INFO')
    info = _parse_info(info_str)

    rsid = get('ID', '.')
    # Try to get rsid from INFO if not in ID field
    if rsid == '.' and 'RS' in info:
        rsid = 'rs' + info['RS'] if not info['RS'].startswith('rs') else info['RS']

    gene = info.get('GENE') or info.get('GENEINFO', '').split(':')[0] or None
    star_allele = info.get('STAR') or info.get('HAPLOTYPE') or None

    try:
        pos = int(get('POS', '0'))
    except ValueError:
        pos = 0

    # Determine gene from chromosomal position if not in INFO
    if not gene:
        gene = _infer_gene_from_position(int(get('CHROM', '0').replace('chr', '') or 0), pos)

    variant = Variant(
        chrom=get('CHROM'),
        pos=pos,
        rsid=rsid,
        ref=get('REF'),
        alt=get('ALT'),
        qual=get('QUAL', '.'),
        filter_status=get('FILTER', '.'),
        info=info,
        gene=gene,
        star_allele=star_allele,
    )
    return variant


def _parse_info(info_str: str) -> Dict[str, str]:
    """Parse the INFO field key=value pairs."""
    result = {}
    if not info_str or info_str == '.':
        return result
    for part in info_str.split(';'):
        if '=' in part:
            key, _, val = part.partition('=')
            result[key.strip()] = val.strip()
        else:
            result[part.strip()] = 'true'
    return result


# Known pharmacogenomic variant positions (simplified reference table)
KNOWN_POSITIONS = {
    # CYP2D6
    ('22', 42522613): ('CYP2D6', 'rs3892097'),
    ('22', 42524945): ('CYP2D6', 'rs1065852'),
    ('22', 42523805): ('CYP2D6', 'rs28371706'),
    ('22', 42525772): ('CYP2D6', 'rs5030655'),
    # CYP2C19
    ('10', 96521657): ('CYP2C19', 'rs4244285'),
    ('10', 96522463): ('CYP2C19', 'rs4986893'),
    ('10', 96540410): ('CYP2C19', 'rs12248560'),
    # CYP2C9
    ('10', 96741053): ('CYP2C9', 'rs1799853'),
    ('10', 96795444): ('CYP2C9', 'rs1057910'),
    # SLCO1B1
    ('12', 21331549): ('SLCO1B1', 'rs4149056'),
    ('12', 21178615): ('SLCO1B1', 'rs2306283'),
    # TPMT
    ('6', 18143955): ('TPMT', 'rs1800460'),
    ('6', 18144133): ('TPMT', 'rs1800462'),
    ('6', 18144097): ('TPMT', 'rs1800584'),
    # DPYD
    ('1', 97915614): ('DPYD', 'rs3918290'),
    ('1', 97981343): ('DPYD', 'rs55886062'),
    ('1', 98348885): ('DPYD', 'rs67376798'),
}

# Approximate chromosomal ranges for each gene
GENE_RANGES = {
    'CYP2D6': ('22', 42_510_000, 42_540_000),
    'CYP2C19': ('10', 96_510_000, 96_610_000),
    'CYP2C9':  ('10', 96_690_000, 96_800_000),
    'SLCO1B1': ('12', 21_100_000, 21_400_000),
    'TPMT':    ('6',  18_110_000, 18_160_000),
    'DPYD':    ('1',  97_500_000, 98_400_000),
}


def _infer_gene_from_position(chrom_raw, pos: int) -> Optional[str]:
    chrom = str(chrom_raw).replace('chr', '').replace('CHR', '')
    for gene, (gc, gstart, gend) in GENE_RANGES.items():
        if chrom == gc and gstart <= pos <= gend:
            return gene
    return None


def _group_by_gene(variants: List[Variant]) -> Dict[str, List[Variant]]:
    """Group variants by their associated gene."""
    grouped: Dict[str, List[Variant]] = {}
    for v in variants:
        gene = v.gene
        if not gene:
            continue
        grouped.setdefault(gene, []).append(v)
    return grouped


def get_star_alleles_for_gene(vcf_result: VCFResult, gene: str) -> List[str]:
    """Extract detected star alleles for a specific gene."""
    variants = vcf_result.gene_variants.get(gene, [])
    alleles = []
    for v in variants:
        if v.star_allele:
            alleles.append(v.star_allele)
    return list(set(alleles))
