"""Round-trip inert text and numeric values through the public CSV writers."""
import csv
import io
import json
import os
import shutil
import subprocess
from contextlib import nullcontext
from types import SimpleNamespace


from fastapi import FastAPI
from fastapi.testclient import TestClient
from openpyxl import Workbook, load_workbook

from wimp import api, production_views

LABELS = ['  plain', 'Sobic.003G258800', 'gene, "copy"', 'line\nbreak', ' =label', '\nlabel',
          '\tlabel', '\rlabel', '+label', '-label', '@label', ' \t@label']
EXPECTED = [*LABELS[:4], *("'" + s for s in LABELS[4:])]
NUMBER = -1.2345678901234567


def test_spreadsheet_import_policy(monkeypatch):
    points = [dict(feature_id=label, observation_id=str(i), dataset_id='d', species='Zm', effect=NUMBER,
                   effect_semantics='direct', status='observed', contributes_to_summary=False)
              for i, label in enumerate(LABELS)]
    result = dict(input='q', points=points, translation_effects=points)
    evidence = dict(release_id='fixture', results=[result], selection_provenance={})
    datasets = [dict(dataset_id='d', label='study')]
    measurements = [dict(p, measurement_id=p['observation_id'], value=NUMBER) for p in points]
    bundle = dict(evidence=evidence, measurements=measurements, selection_provenance={})
    php = os.environ.get('PHP_BIN') or shutil.which('php')
    assert php, 'Set PHP_BIN to the qualification PHP CLI'
    harness = r"""
        require 'hosting/shared/backend.php'; require 'hosting/shared/views.php';
        [$bundle,$datasets,$kind]=json_decode(stream_get_contents(STDIN),true);
        $st=(new ReflectionClass(\Wimp\Shared\Store::class))->newInstanceWithoutConstructor();
        $st->manifest=['release_id'=>'fixture'];$st->datasets=$datasets;$_GET['columns']='full';
        if($kind==='v1')\Wimp\Shared\csvExport($bundle['evidence'],$datasets);
        else \Wimp\Shared\exportV2($st,$bundle,$kind);
    """

    def check(raw, label, number):
        rows = list(csv.DictReader(io.StringIO(raw, newline=''), strict=True))
        assert [row[label] for row in rows] == EXPECTED
        assert all(None not in row and row[number] == str(NUMBER) for row in rows)

        workbook = Workbook()
        for row in rows:
            workbook.active.append([row[label], float(row[number])])
        stream = io.BytesIO()
        workbook.save(stream)
        stream.seek(0)
        imported = list(load_workbook(stream).active.rows)
        assert [text.value for text, _ in imported] == [s.replace("\r", "\n") for s in EXPECTED]
        assert all(text.data_type == 's' and value.data_type == 'n' for text, value in imported)
        # Workbook numeric serialization rounds the last binary64 digit.
        assert all(abs(value.value - NUMBER) < 1e-14 for _, value in imported)

    store = SimpleNamespace(datasets=datasets, manifest={'release_id':'fixture'}, request_connection=nullcontext)
    monkeypatch.setattr(api, 'current', lambda: store)
    monkeypatch.setattr(api, 'evidence_for', lambda selection: evidence)
    monkeypatch.setattr(production_views, 'bundle', lambda *_: bundle)
    app = FastAPI()
    app.add_api_route('/api/v1/export', api.export, methods=['POST'])
    app.include_router(production_views.router(api.current, lambda selection: None, api.evidence_for))
    with TestClient(app) as client:
        for kind in ['v1', 'observations', 'measurements', 'translation']:
            path = '/api/v1/export' if kind == 'v1' else '/api/v2/export'
            params = {'columns': 'full'} if kind == 'v1' else {'kind': kind, 'columns': 'full'}
            response = client.post(path, params=params, json={'identifiers':['q']})
            response.raise_for_status()
            check(response.text, 'feature_id', 'value' if kind == 'measurements' else 'effect')
    for kind in ['v1', 'observations', 'measurements', 'translation']:
        raw = subprocess.check_output([php, '-r', harness], input=json.dumps([bundle, datasets, kind]).encode())
        check(raw.decode(), 'feature_id', 'value' if kind == 'measurements' else 'effect')
    raw = subprocess.check_output(['node','scripts/validation_visible_csv.mjs','--import-fixture'],
                                  input=json.dumps(LABELS).encode()).decode()
    check(raw, 'Locus', 'log2 (BS/M)')
    print(json.dumps(dict(labels=LABELS, imported=EXPECTED, numeric=NUMBER, exporters=9)))
