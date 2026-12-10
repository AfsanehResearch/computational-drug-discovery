"""Command-line interface for molecular scaffold analysis."""

import argparse
import logging
import sys
from pathlib import Path
from typing import Sequence

from .pipeline import run_pipeline


logger = logging.getLogger("scaffold_analysis")


def configure_logging(verbose: bool = False) -> None:
    """Configure application logging."""
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.INFO,
        format="%(levelname)s: %(message)s",
    )


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line argument parser."""
    parser = argparse.ArgumentParser(
        prog="scaffold-analysis",
        description=(
            "Analyze molecular structures and Bemis-Murcko scaffolds "
            "from a CSV compound dataset."
        ),
    )

    parser.add_argument(
        "--input",
        type=Path,
        required=True,
        help="Path to the input CSV compound dataset.",
    )

    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("results"),
        help="Directory for generated output files (default: results).",
    )

    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Enable detailed logging.",
    )

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Run the command-line application.

    Returns:
        0 if analysis and validation succeed.
        1 if analysis completes but output validation fails.
        2 if an expected execution error occurs.
    """
    parser = build_parser()
    args = parser.parse_args(argv)

    configure_logging(args.verbose)

    logger.info("Starting molecular scaffold analysis.")
    logger.info("Input file: %s", args.input)
    logger.info("Output directory: %s", args.output_dir)

    try:
        result = run_pipeline(
            input_path=args.input,
            output_dir=args.output_dir,
        )
    except (OSError, TypeError, ValueError) as exc:
        logger.error("Pipeline execution failed: %s", exc)
        return 2

    report = result["validation_report"]

    logger.info(
        "Input compounds: %d",
        report["input_count"],
    )
    logger.info(
        "Analyzed compounds: %d",
        report["analysis_record_count"],
    )
    logger.info(
        "Rejected compounds: %d",
        report["invalid_compound_count"],
    )
    logger.info(
        "Scaffold groups: %d",
        len(result["scaffold_groups_df"]),
    )

    for output_name, output_path in result["output_paths"].items():
        logger.info("Generated %s: %s", output_name, output_path)

    if report["overall_validation_passed"]:
        logger.info("All output validation checks passed.")
        logger.info("Analysis completed successfully.")
        return 0

    logger.error("Output validation failed.")

    for validation_name, validation_result in report["validation"].items():
        for error in validation_result["errors"]:
            logger.error(
                "%s | compound_id=%s | %s",
                validation_name,
                error["compound_id"],
                "; ".join(error["validation_errors"]),
            )

    logger.error(
        "Diagnostic outputs were saved to: %s",
        args.output_dir,
    )
    return 1


if __name__ == "__main__":
    sys.exit(main())
