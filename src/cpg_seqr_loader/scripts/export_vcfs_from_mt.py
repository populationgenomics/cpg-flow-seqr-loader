"""
takes a path to a densified MT, instead of carrying out the densification within this workflow

Additional arguments:
    --sites_only: optional, if used write a sites-only VCF directory to this location
                  it's far more efficient for Hail to write out a VCF per-partition, rather than a single VCF
                  this also prevents the need for writing out a single VCF, then fragmenting that to run VEP, VQSR
    --separate_header: optional, if used write a sites-only VCF directory with a separate header to this location
                  this makes the VCF write more efficient, and is easily rejoined into a single VCF using compose
                  for situations where we need a single whole-genome/exome VCF (e.g. VQSR training)
"""

import argparse

import loguru

import hail as hl

from cpg_flow import utils
from cpg_utils import config, hail_batch


def main(
    mt_path: str,
    sites_only: str | None = None,
    separate_header: str | None = None,
) -> None:
    """
    Load a dense MatrixTable with split multiallelics
    - defaulting to the most computationally efficient coalesce, instead of a full repartition
    - option to override this with a naive coalesce, or a shuffle repartition

    Args:
        mt_path (str): dense MT, generated in a separate workflow
        sites_only (str): optional, if used write a sites-only VCF directory to this location
        separate_header (str): optional, write a sites-only VCF directory with a separate header to this location
    """

    hail_batch.init_batch(
        worker_memory=config.config_retrieve(['combiner', 'worker_memory']),
        worker_cores=config.config_retrieve(['combiner', 'worker_cores']),
        driver_memory=config.config_retrieve(['combiner', 'driver_memory']),
        driver_cores=config.config_retrieve(['combiner', 'driver_cores']),
    )

    # check here to see if we can reuse the dense MT, and we only need to export as VCF representations
    if not utils.can_reuse(mt_path):
        raise ValueError(f'Provided path for MT: {mt_path} - please enuere this data exists.')

    if not (sites_only or separate_header):
        return

    sites_only_ht = hl.read_matrix_table(mt_path).rows()

    # write a directory containing all the per-partition VCF fragments, each with a VCF header
    if sites_only:
        loguru.logger.info('Writing sites-only VCF, header-per-shard')
        hl.export_vcf(sites_only_ht, sites_only, tabix=True, parallel='header_per_shard')

    # write a directory containing all the per-partition VCF fragments, with a separate VCF header file
    if separate_header:
        loguru.logger.info('Writing sites-only VCF, separate-header')
        hl.export_vcf(sites_only_ht, separate_header, tabix=True, parallel='separate_header')


def cli_main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        '--input',
        help='Path to the input MT',
        required=True,
    )
    parser.add_argument(
        '--sites_only',
        help='Specify an output path for a sites-only VCF, or None',
    )
    parser.add_argument(
        '--separate_header',
        help='Specify an output path for a sites-only VCF, with a separate header file, or None',
    )
    args = parser.parse_args()
    main(
        mt_path=args.input,
        sites_only=args.sites_only,
        separate_header=args.separate_header,
    )


if __name__ == '__main__':
    cli_main()
