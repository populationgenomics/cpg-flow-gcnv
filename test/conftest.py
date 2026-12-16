"""Metamist-shaped fixtures shared by the sample sheet and stub-run tests. Metamist is never contacted."""

from dataclasses import dataclass
from pathlib import Path

import pytest

PROJECT = 'ds'  # the analysis dataset
OTHER = 'other'  # a second dataset, so runs span two


def touch(path: Path, text: str = '') -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return str(path)


def sg(
    sg_id: str,
    analyses: list[dict] | None = None,
    project: str = PROJECT,
    participant: str | None = None,
    **fields: object,
) -> dict:
    """A sequencing group, shaped like the sample sheet query's cohort SGs. Its participant is P<n> for CPG<n>."""
    return {
        'id': sg_id,
        'type': 'exome',
        'technology': 'short-read',
        'sample': {
            'project': {'name': project},
            'participant': {'externalId': participant or sg_id.replace('CPG', 'P')},
        },
        'analyses': analyses or [],
    } | fields


def cohort(
    cohort_id: str,
    sgs: list[dict],
    project: str = PROJECT,
    analyses: list[dict] | None = None,
    status: str = 'active',
) -> dict:
    return {
        'id': cohort_id,
        'status': status,
        'project': {'name': project},
        'analyses': analyses or [],
        'sequencingGroups': sgs,
    }


def project(analyses: list[dict] | None = None, pedigree: list[dict] | None = None) -> dict:
    """A project as the per-project query returns it."""
    return {'analyses': analyses or [], 'pedigree': pedigree or []}


def ped(participant: str, family: int | None, **fields: object) -> dict:
    """
    A pedigree row as Metamist returns it, keyed by participant external IDs, with internal family IDs. fields may set
    paternal_id, maternal_id, sex and affected.
    """
    row = {'family_id': family, 'individual_id': participant, 'paternal_id': None, 'maternal_id': None}
    return row | {'sex': 0, 'affected': 0} | fields


def cram_analysis(analysis_id: int, output: str, **meta: str) -> dict:
    """A CRAM analysis as nf-align registers it."""
    secondary = {'index': {'path': f'{output}.crai'}}
    return {'id': analysis_id, 'type': 'cram', 'outputs': {'path': output, 'secondary_files': secondary}, 'meta': meta}


def cohort_vcf_analysis(
    analysis_id: int,
    vcf: str,
    capture: str,
    active: bool = True,
    status: str = 'COMPLETED',
) -> dict:
    """A gcnv_cohort_vcf analysis as this pipeline registers it, as the cohort query returns it (unfiltered)."""
    return {
        'id': analysis_id,
        'type': 'gcnv_cohort_vcf',
        'status': status,
        'active': active,
        'outputs': {'path': vcf, 'secondary_files': {'index': {'path': f'{vcf}.tbi'}}},
        'meta': {'capture': capture, 'qc_failures': '{}', 'sequencing_type': 'exome'},
    }
