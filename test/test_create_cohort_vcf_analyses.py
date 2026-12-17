"""create_cohort_vcf_analyses.py: finding cpg-flow-gcnv's cohort VCFs, and what would be registered for them.
Metamist and storage are patched: the existence check and the QC status listing read local files under gs:// paths'
stand-ins."""

import json
from pathlib import Path

import pytest  # ignore: F401
from conftest import touch

from cpg_gcnv.scripts import create_cohort_vcf_analyses as adopt

CAPTURE = 'gs://captures/a.interval_list'


@pytest.fixture
def buckets(tmp_path, monkeypatch) -> Path:
    """gs://<bucket>/<path> -> <tmp_path>/<bucket>/<path>, for both the existence check and the listing."""

    def local(path: str) -> Path:
        return tmp_path / str(path).removeprefix('gs://')

    monkeypatch.setattr(adopt, 'exists', lambda path: local(path).exists())
    monkeypatch.setattr(adopt, 'to_path', local)
    return tmp_path


def cpg_flow_outputs(root: Path, dataset: str, cohort_id: str, statuses: dict[str, str], index: bool = True) -> str:
    """A cohort VCF and QC status files where cpg-flow-gcnv wrote them. Returns the VCF's gs:// path."""
    path = f'cpg-{dataset}-main/exome/gcnv/{cohort_id}'
    touch(root / path / 'FastCombineGCNVs' / 'gcnv_joint_call.vcf.bgz')
    if index:
        touch(root / path / 'FastCombineGCNVs' / 'gcnv_joint_call.vcf.bgz.tbi')
    for sg_id, status in statuses.items():
        touch(root / path / 'RecalculateClusteredQuality' / f'{sg_id}.qc_status.txt', f'{status}\n')
    return f'gs://{path}/FastCombineGCNVs/gcnv_joint_call.vcf.bgz'


def cohorts(*ids: str, registered: tuple = ()) -> dict:
    analyses = {'id': 1, 'type': 'gcnv_cohort_vcf', 'status': 'COMPLETED', 'active': True}
    return {
        'cohorts': [
            {'id': i, 'project': {'name': 'proj'}, 'analyses': [analyses] if i in registered else []} for i in ids
        ],
    }


def test_each_cohort_vcf_found_once_is_registered_in_the_cohorts_project(buckets, monkeypatch):
    vcf = cpg_flow_outputs(buckets, 'seqr', 'COH1', {'CPG1': 'PASS', 'CPG2': 'EXCESSIVE_NUMBER_OF_EVENTS'})
    cpg_flow_outputs(buckets, 'seqr', 'COH2', {})
    cpg_flow_outputs(buckets, 'other', 'COH2', {})  # in two analysis datasets: an error
    cpg_flow_outputs(buckets, 'seqr', 'COH3', {}, index=False)  # no index: an error
    monkeypatch.setattr(adopt, 'query', lambda _q, variables: cohorts(*variables['cohorts'], registered=('COH5',)))
    created = []
    monkeypatch.setattr(adopt, 'create_new', lambda **kwargs: created.append(kwargs))

    captures = {f'COH{i}': CAPTURE for i in range(1, 6)}  # COH4 has no VCF; COH5 is already registered
    failed = adopt.main(captures, ['seqr', 'other'], test=False, dry_run=None)

    assert created == [
        {
            'project': 'proj',
            'output': vcf,
            'analysis_type': 'gcnv_cohort_vcf',
            'meta': {
                'capture': CAPTURE,
                'qc_failures': '{"CPG2":"EXCESSIVE_NUMBER_OF_EVENTS"}',
                'sequencing_type': 'exome',
                'adopted_from': 'cpg-flow-gcnv',
            },
            'secondary': {'index': f'{vcf}.tbi'},
            'cohorts': ['COH1'],
        },
    ]
    assert {r.cohort_id: r.errors for r in failed} == {
        'COH2': [
            'found in more than one analysis dataset: '
            'gs://cpg-seqr-main/exome/gcnv/COH2/FastCombineGCNVs/gcnv_joint_call.vcf.bgz, '
            'gs://cpg-other-main/exome/gcnv/COH2/FastCombineGCNVs/gcnv_joint_call.vcf.bgz',
        ],
        'COH3': ['gs://cpg-seqr-main/exome/gcnv/COH3/FastCombineGCNVs/gcnv_joint_call.vcf.bgz exists without its pair '
                 '(VCF and .tbi)'],
    }  # fmt: skip


def test_a_dry_run_registers_nothing(buckets, monkeypatch, tmp_path):
    cpg_flow_outputs(buckets, 'seqr', 'COH1', {})
    monkeypatch.setattr(adopt, 'query', lambda _q, variables: cohorts(*variables['cohorts']))
    monkeypatch.setattr(adopt, 'create_new', lambda **_kwargs: pytest.fail('registered on a dry run'))
    adopt.main({'COH1': CAPTURE}, ['seqr'], test=False, dry_run=str(tmp_path / 'dry.json'))
    written = json.loads((tmp_path / 'dry.json').read_text())
    assert [r['cohort_id'] for r in written['to_register']] == ['COH1']
    assert written['to_register'][0]['meta']['qc_failures'] == '{}'


def test_test_buckets_are_searched_with_test(buckets, monkeypatch):
    path = 'cpg-seqr-test/exome/gcnv/COH1/FastCombineGCNVs/gcnv_joint_call.vcf.bgz'
    touch(buckets / path)
    touch(buckets / f'{path}.tbi')
    monkeypatch.setattr(adopt, 'query', lambda _q, variables: cohorts(*variables['cohorts']))
    created = []
    monkeypatch.setattr(adopt, 'create_new', lambda **kwargs: created.append(kwargs))
    adopt.main({'COH1': CAPTURE}, ['seqr'], test=True, dry_run=None)
    assert [c['output'] for c in created] == [f'gs://{path}']
