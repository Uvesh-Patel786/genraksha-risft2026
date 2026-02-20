"""
PharmaGuard Backend — Pharmacogenomic Risk Prediction System
RIFT 2026 Hackathon · Pharmacogenomics / Explainable AI Track
"""

from flask import Flask, request, jsonify, send_from_directory
from flask_cors import CORS
import os
import json
import uuid
from datetime import datetime, timezone

from vcf_parser import parse_vcf
from pharma_engine import PharmaEngine

app = Flask(__name__, static_folder='../frontend', static_url_path='')
CORS(app)

engine = PharmaEngine()

# ─── STATIC FRONTEND ──────────────────────────────────────────────────────────
@app.route('/')
def index():
    return send_from_directory(app.static_folder, 'index.html')

# ─── HEALTH CHECK ─────────────────────────────────────────────────────────────
@app.route('/api/health')
def health():
    return jsonify({'status': 'ok', 'version': '2.6.0', 'timestamp': datetime.now(timezone.utc).isoformat()})

# ─── MAIN ANALYSIS ENDPOINT ───────────────────────────────────────────────────
@app.route('/api/analyze', methods=['POST'])
def analyze():
    # ── Validate inputs ───────────────────────────────────────────────────────
    if 'vcf_file' not in request.files:
        return jsonify({'error': 'No VCF file provided.'}), 400

    vcf_file = request.files['vcf_file']
    if not vcf_file.filename.endswith('.vcf'):
        return jsonify({'error': 'File must be a .vcf file.'}), 400

    drugs_raw = request.form.getlist('drugs')
    if not drugs_raw:
        return jsonify({'error': 'At least one drug must be specified.'}), 400

    # Filter and validate drugs
    supported = {'CODEINE', 'WARFARIN', 'CLOPIDOGREL', 'SIMVASTATIN', 'AZATHIOPRINE', 'FLUOROURACIL'}
    drugs = []
    for d in drugs_raw:
        for part in d.split(','):
            clean = part.strip().upper()
            if clean:
                drugs.append(clean)

    drug = drugs[0]  # Primary drug for this response (array-of-results for multi-drug available)

    # ── Parse VCF ─────────────────────────────────────────────────────────────
    vcf_content = vcf_file.read().decode('utf-8')
    try:
        vcf_result = parse_vcf(vcf_content)
    except Exception as e:
        return jsonify({'error': f'VCF parsing failed: {str(e)}'}), 422

    # ── Run pharmacogenomic analysis ──────────────────────────────────────────
    try:
        results = engine.analyze(vcf_result, drug)
    except Exception as e:
        return jsonify({'error': f'Analysis failed: {str(e)}'}), 500

    # Build multi-drug results if needed
    all_results = [results]
    for extra_drug in drugs[1:]:
        try:
            extra = engine.analyze(vcf_result, extra_drug)
            all_results.append(extra)
        except Exception:
            pass

    # Always return consistent format so frontend handles single & multi-drug the same way
    return jsonify({'results': all_results, 'primary': all_results[0]})


# ─── SUPPORTED DRUGS ──────────────────────────────────────────────────────────
@app.route('/api/drugs')
def list_drugs():
    return jsonify({
        'supported_drugs': [
            'CODEINE', 'WARFARIN', 'CLOPIDOGREL',
            'SIMVASTATIN', 'AZATHIOPRINE', 'FLUOROURACIL'
        ]
    })


if __name__ == '__main__':
    port = int(os.environ.get('PORT', 5000))
    debug = os.environ.get('FLASK_ENV', 'production') == 'development'
    app.run(host='0.0.0.0', port=port, debug=debug)
