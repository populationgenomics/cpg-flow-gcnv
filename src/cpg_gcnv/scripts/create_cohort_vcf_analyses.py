#!/usr/bin/env python3

"""
Register the cohort VCFs cpg-flow-gcnv made as `gcnv_cohort_vcf` analyses, so that nf-gcnv reuses them rather than
training their cohorts again (docs/DESIGN.md, "Adopting cpg-flow-gcnv's cohort VCFs").

cpg-flow-gcnv wrote each cohort's VCF to its run's analysis dataset:
    gs://cpg-<ds>-main/exome/gcnv/<cohort>/FastCombineGCNVs/gcnv_joint_call.vcf.bgz (+ .tbi)
and registered nothing per cohort. For each cohort given, this looks for that VCF and its index in each analysis
dataset given:
- found in exactly one: registered at its existing path, in the cohort's own project, linked to the cohort, as
  main.nf's REGISTER_COHORT_VCF would: the VCF with its index as a secondary file, and capture, qc_failures and
  sequencing_type in the meta, with adopted_from = cpg-flow-gcnv. qc_failures is read from the cohort's
  RecalculateClusteredQuality/<sg>.qc_status.txt files beside it, where those exist (SG -> status, non-PASS only)
- found in more than one, or a VCF without its index (or the reverse): an error, and nothing is registered for the
  cohort. The script exits non-zero at the end, after registering the rest
- found in none: skipped, with a warning
- a cohort that already has an active gcnv_cohort_vcf is skipped

cpg-flow-gcnv didn't record captures, so each cohort's comes from the operator, as nf-gcnv's cohort_captures does.
It must be the capture nf-gcnv runs will give for the cohort, or they'll fail on the mismatch.

    create_cohort_vcf_analyses.py --cohort-captures COH1=gs://.../a.interval_list COH2=gs://.../b.interval_list \\
        --analysis-datasets seqr-exomes other-ds --dry-run cohort_vcfs.json
"""

import argparse
import json
import logging
import sys
from dataclasses import asdict, dataclass, field

from cpg_utils import to_path

# a functools.cache decorated existence checker, running one query per directory
from cpg_utils.existence_checks import exists
from cpg_utils.metamist_registration import create_new

from metamist.graphql import gql, query

ANALYSIS_TYPE = 'gcnv_cohort_vcf'

logger = logging.getLogger(__name__)

COHORTS_QUERY = """
query AdoptCohortVcfs($cohorts: [String!]!) {
    cohorts(id: {in_: $cohorts}) {
        id
        project {
            name
        }
        analyses {
            id
            type
            status
            active
        }
    }
}
"""


@dataclass
class CohortVcf:
    """One cohort's cpg-flow-gcnv VCF, as found."""

    cohort_id: str
    project: str  # the cohort's Metamist project, where the analysis goes
    capture: str
    vcf: str = ''
    qc_failures: dict[str, str] = field(default_factory=dict)
    errors: list[str] = field(default_factory=list)  # anything here stops the cohort being registered

    @property
    def meta(self) -> dict[str, str]:
        # a string, as main.nf's REGISTER_COHORT_VCF has to pass it on the command line
        return {
            'capture': self.capture,
            'qc_failures': json.dumps(self.qc_failures, separators=(',', ':'), sort_keys=True),
            'sequencing_type': 'exome',
            'adopted_from': 'cpg-flow-gcnv',
        }


def bucket(dataset: str, test: bool) -> str:
    """A dataset's main bucket, or its test bucket, as main.nf's bucket()."""
    return f'gs://cpg-{dataset}-{"test" if test else "main"}'


def cohort_dir(dataset: str, cohort_id: str, test: bool) -> str:
    """Where cpg-flow-gcnv wrote a cohort's outputs in one analysis dataset."""
    return f'{bucket(dataset, test)}/exome/gcnv/{cohort_id}'


def qc_failures(cohort_path: str) -> dict[str, str]:
    """Each SG's non-PASS QC status, from RecalculateClusteredQuality/<sg>.qc_status.txt."""
    failures = {}
    for status_file in sorted(to_path(f'{cohort_path}/RecalculateClusteredQuality').glob('*.qc_status.txt')):
        status = status_file.read_text().strip()
        if status != 'PASS':
            failures[status_file.name.removesuffix('.qc_status.txt')] = status
    return failures


def find(cohort: dict, capture: str, datasets: list[str], test: bool) -> CohortVcf:
    """A cohort's VCF, looked for in each analysis dataset."""
    record = CohortVcf(cohort_id=cohort['id'], project=cohort['project']['name'], capture=capture)
    found = []
    for dataset in datasets:
        path = cohort_dir(dataset, cohort['id'], test)
        vcf = f'{path}/FastCombineGCNVs/gcnv_joint_call.vcf.bgz'
        present = [p for p in [vcf, f'{vcf}.tbi'] if exists(p)]
        if len(present) == 1:
            record.errors.append(f'{present[0]} exists without its pair (VCF and .tbi)')
        elif present:
            found.append((path, vcf))
    if len(found) > 1:
        record.errors.append(f'found in more than one analysis dataset: {", ".join(vcf for _, vcf in found)}')
    elif found:
        path, record.vcf = found[0]
        record.qc_failures = qc_failures(path)
    return record


def register(record: CohortVcf) -> None:
    """Create the gcnv_cohort_vcf analysis. create_new fails if any file doesn't exist."""
    if record.errors or not record.vcf:
        raise ValueError(f'{record.cohort_id}: refusing to register, {record.errors or "no VCF"}')
    create_new(
        project=record.project,
        output=record.vcf,
        analysis_type=ANALYSIS_TYPE,
        meta=record.meta,
        secondary={'index': f'{record.vcf}.tbi'},
        cohorts=[record.cohort_id],
    )


def already_registered(cohort: dict) -> bool:
    return any(
        a['type'] == ANALYSIS_TYPE and a.get('active') and a.get('status') == 'COMPLETED' for a in cohort['analyses']
    )


def main(captures: dict[str, str], datasets: list[str], test: bool, dry_run: str | None) -> list[CohortVcf]:
    """
    Registers (or, for a dry run, writes out) every cohort VCF found once. Returns the cohorts with errors, which
    are never registered.
    """
    cohorts = query(gql(COHORTS_QUERY), variables={'cohorts': sorted(captures)})['cohorts']
    if missing := sorted(set(captures) - {c['id'] for c in cohorts}):
        raise ValueError(f'Cohorts missing, or not visible to you: {missing}')

    records = []
    for cohort in sorted(cohorts, key=lambda c: c['id']):
        if already_registered(cohort):
            logger.info(f'{cohort["id"]}: already has a {ANALYSIS_TYPE} analysis')
            continue
        record = find(cohort, captures[cohort['id']], datasets, test)
        if not record.vcf and not record.errors:
            logger.warning(f'{cohort["id"]}: no cpg-flow-gcnv VCF in {", ".join(datasets)}')
            continue
        records.append(record)

    complete = [r for r in records if not r.errors]
    failed = [r for r in records if r.errors]
    for record in failed:
        logger.error(f'{record.cohort_id}: not registering. {"; ".join(record.errors)}')
    logger.info(f'{len(complete)} {ANALYSIS_TYPE} analyses to create, {len(failed)} cohorts with errors')

    if dry_run:
        with open(dry_run, 'w') as handle:
            json.dump(
                {
                    'to_register': [asdict(r) | {'meta': r.meta} for r in complete],
                    'errors': [asdict(r) for r in failed],
                },
                handle,
                indent=2,
            )
        logger.info(f'Dry run: wrote {len(complete)} records and {len(failed)} errors to {dry_run}')
        return failed

    for record in complete:
        register(record)
        logger.info(f'Registered {ANALYSIS_TYPE} for {record.cohort_id} in {record.project}: {record.vcf}')
    return failed


def parse_captures(pairs: list[str]) -> dict[str, str]:
    """COH1=uri pairs -> {cohort: capture}."""
    captures = {}
    for pair in pairs:
        cohort_id, sep, capture = pair.partition('=')
        if not sep or not cohort_id or not capture:
            raise ValueError(f'--cohort-captures takes COHORT=capture pairs, got {pair!r}')
        captures[cohort_id] = capture
    return captures


def cli_main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--cohort-captures', required=True, nargs='+', help='COHORT=capture interval list pairs')
    parser.add_argument(
        '--analysis-datasets',
        required=True,
        nargs='+',
        help='the analysis datasets of the cpg-flow-gcnv runs, where the cohort VCFs are',
    )
    parser.add_argument('--test', action='store_true', help="look in the analysis datasets' -test buckets")
    parser.add_argument(
        '--dry-run',
        metavar='JSON',
        help='Write the cohort VCFs found to this file, instead of creating analyses in Metamist.',
    )
    args = parser.parse_args()

    logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')
    if failed := main(parse_captures(args.cohort_captures), args.analysis_datasets, args.test, args.dry_run):
        sys.exit(f'{len(failed)} cohorts were not registered, see the errors')


if __name__ == '__main__':
    cli_main()
