import os
from pathlib import Path
import shutil


def load_config(root):
    project = Path(os.environ["G4_ROOT"]).expanduser().resolve()
    data = project / "analysis/9v9"
    output = Path(os.environ.get("G4_OUTPUT", Path(__file__).resolve().parents[1] / "results"))
    motif_rel = Path("2analysis/1state_eRNA/3TSS_comparison/3TSSG4/7eRNA_TSS_motif")
    def input_path(relative):
        candidate = output / relative
        return candidate if candidate.exists() else data / relative
    def executable(variable, name):
        command = os.environ.get(variable, name)
        path = shutil.which(command)
        return path or command
    return {
        "cells": ["HEPG2", "K562"], "upstream_bp": 150, "downstream_bp": 50,
        "seed": 20261126, "shuffle_copies": 5, "fimo_site_p": 1e-4,
        "min_n_enrichment": 20, "min_n_denovo": 100, "threads": int(os.environ.get("THREADS", 4)),
        "paths": {
            "genome": os.environ.get("HG38_FASTA", ""),
            "tss_source": str(input_path(motif_rel.parent / "6eRNA_cate_G4signal")),
            "tss_classified": str(input_path("2analysis/1state_eRNA/3TSS_comparison/1TSScategory")),
            "g4_source": str(input_path(motif_rel.parent / "3strandG4")),
            "homer_db": os.environ.get("HOMER_DB", str(data / motif_rel / "0shared/databases/HOMER_v5.1_known.motifs")),
            "meme_db": os.environ.get("JASPAR_MEME", str(data / motif_rel / "0shared/databases/JASPAR2022_CORE_vertebrates_non-redundant_pfms_meme.txt")),
            "homer": executable("HOMER", "findMotifs.pl"),
            "fimo": executable("FIMO", "fimo"), "streme": executable("STREME", "streme"),
            "tomtom": executable("TOMTOM", "tomtom"),
            "shuffle": executable("FASTA_SHUFFLE", "fasta-shuffle-letters"),
            "markov": executable("FASTA_MARKOV", "fasta-get-markov")
        }
    }
