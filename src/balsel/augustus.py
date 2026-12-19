"""AUGUSTUS gene prediction. Ported from legacy ``make_outputs.run_augustus_on_fasta`` and
``prepare_alignment.prepare_augustus_reference``.
"""

from __future__ import annotations

import os
import subprocess
from concurrent.futures import ThreadPoolExecutor

from . import tools
from .log import get_logger

log = get_logger("augustus")


def augustus_output_path(fa_path: str, gff3: bool, suffix: str = "") -> str:
    """Output file of an AUGUSTUS run: next to the FASTA, with the extension .gff or .gff3.

    Args:
        fa_path: the input FASTA.
        gff3: GFF3 output (else GFF).
        suffix: added to the file name before the extension, e.g. "_AUGUSTUS".
    """
    base = os.path.splitext(os.path.basename(fa_path))[0]
    ext = "gff3" if gff3 else "gff"
    return os.path.join(os.path.dirname(fa_path), f"{base}{suffix}.{ext}")


def run_augustus(
    fa_path: str, species: str, gff3: bool = False, suffix: str = "", extra_args: list[str] | None = None
) -> str:
    """Run AUGUSTUS on one FASTA file; the output goes next to it. An existing output is kept.

    The output is written to ``<output>.part`` first and renamed when AUGUSTUS has finished.

    Args:
        fa_path: the input FASTA.
        species: AUGUSTUS species name (``augustus_species``).
        gff3: GFF3 output (else GFF).
        suffix: added to the output file name, e.g. "_AUGUSTUS".
        extra_args: extra AUGUSTUS options (``augustus.extra_args``), passed before the FASTA file.

    Returns:
        The output path.
    """
    output_path = augustus_output_path(fa_path, gff3, suffix)
    if os.path.exists(output_path):
        log.info("AUGUSTUS output exists, skipped: %s", output_path)
        return output_path
    tools.require("augustus")
    log.debug("Running AUGUSTUS on %s", fa_path)
    tmp = f"{output_path}.part"
    try:
        tools.run(
            [
                "augustus",
                f"--species={species}",
                f"--gff3={'on' if gff3 else 'off'}",
                *(extra_args or []),
                fa_path,
            ],
            stdout_path=tmp,
            capture_stderr=True,
        )
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise
    os.replace(tmp, output_path)
    return output_path


def annotate_reference(
    ref_assembly: str, species: str, parallel: bool = True, extra_args: list[str] | None = None
) -> tuple[str, str]:
    """Predict genes on the whole reference twice, once in GFF and once in GFF3 format (the thesis code uses both).

    Args:
        ref_assembly: reference genome FASTA.
        species: AUGUSTUS species name.
        parallel: run the two predictions at the same time; the output is the same.
        extra_args: extra AUGUSTUS options.

    Returns:
        (GFF path, GFF3 path).
    """
    log.info(
        "AUGUSTUS on the reference %s (GFF and GFF3%s)", ref_assembly, ", in parallel" if parallel else ""
    )
    if parallel:
        with ThreadPoolExecutor(max_workers=2) as pool:
            f_gff = pool.submit(run_augustus, ref_assembly, species, False, "_AUGUSTUS", extra_args)
            f_gff3 = pool.submit(run_augustus, ref_assembly, species, True, "_AUGUSTUS", extra_args)
            return f_gff.result(), f_gff3.result()
    return (
        run_augustus(ref_assembly, species, False, "_AUGUSTUS", extra_args),
        run_augustus(ref_assembly, species, True, "_AUGUSTUS", extra_args),
    )


def annotate_directory(
    input_dir: str, species: str, gff3: bool = True, extra_args: list[str] | None = None, workers: int = 1
) -> None:
    """Run AUGUSTUS on every .fa file below a folder (sorted).

    Failures are logged, as in the thesis code, and do not stop the run. Each file gets its own output, so the
    results do not depend on ``workers``.

    Args:
        input_dir: folder searched recursively for .fa files.
        species: AUGUSTUS species name.
        gff3: GFF3 output (else GFF).
        extra_args: extra AUGUSTUS options.
        workers: number of files annotated at the same time.
    """
    fa_files = []
    for root, _, files in os.walk(input_dir):
        fa_files.extend(os.path.join(root, f) for f in files if f.endswith(".fa"))

    def annotate(fa_path: str) -> None:
        """Annotate one file and log a failure instead of raising it.

        Args:
            fa_path: the FASTA file.
        """
        try:
            run_augustus(fa_path, species, gff3, extra_args=extra_args)
        except subprocess.CalledProcessError as err:
            log.error("AUGUSTUS failed on %s: %s", fa_path, err)

    with ThreadPoolExecutor(max_workers=max(1, int(workers))) as pool:
        list(pool.map(annotate, sorted(fa_files)))
