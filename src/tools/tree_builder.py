# core/tools/tree_builder.py
import subprocess
import tempfile
import threading
import gi

gi.require_version("Gtk", "4.0")
from gi.repository import Gtk, GLib


def run_phylogeny_pipeline(msa_fasta, output_tree_file, log_callback, done_callback):
    """
    Run modeltest-ng to find the best model, then use raxml-ng to build the tree.
    """

    def _pipeline():
        try:
            # 1. Run modeltest-ng
            log_callback("Running modeltest-ng to find the best model...")
            mt_cmd = ["modeltest-ng", "-i", msa_fasta, "-o", msa_fasta + ".modeltest"]
            mt_result = subprocess.run(
                mt_cmd, capture_output=True, text=True, check=True
            )
            log_callback(mt_result.stdout)

            # Parse best model from output file
            best_model = "GTR+G"  # Fallback
            with open(msa_fasta + ".modeltest") as f:
                for line in f:
                    if "Best model" in line or "Model:" in line:
                        best_model = line.split(":")[-1].strip()
                        break
            log_callback(f"Best model found: {best_model}")

            # 2. Run raxml-ng
            log_callback("Running raxml-ng to build the tree...")
            raxml_cmd = [
                "raxml-ng",
                "--all",
                "--msa",
                msa_fasta,
                "--model",
                best_model,
                "--prefix",
                output_tree_file + ".raxml",
                "--threads",
                "2",
            ]
            raxml_result = subprocess.run(
                raxml_cmd, capture_output=True, text=True, check=True
            )
            log_callback(raxml_result.stdout)

            done_callback(True, f"Tree built successfully. Best model: {best_model}")

        except subprocess.CalledProcessError as e:
            done_callback(False, f"Error: {e.stderr}")
        except Exception as e:
            done_callback(False, f"General Error: {str(e)}")

    threading.Thread(target=_pipeline, daemon=True).start()
