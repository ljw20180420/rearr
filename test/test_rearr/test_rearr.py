import filecmp
import os
import subprocess
import unittest
from tempfile import mkstemp

import numpy as np

from ..utils.random_seq_methods import SNP_DNA, generate_random_DNA, indel_DNA


class TestRearrangementHelp(unittest.TestCase):
    def test_help(self):
        result = subprocess.run(
            "rearrangement -h",
            capture_output=True,
            shell=True,
            executable="/bin/bash",
            check=True,
        )
        self.assertTrue(result.stdout.decode().startswith("### Basic Usage"))
        result = subprocess.run(
            "rearrangement -help",
            capture_output=True,
            shell=True,
            executable="/bin/bash",
            check=True,
        )
        self.assertTrue(result.stdout.decode().startswith("### Basic Usage"))
        result = subprocess.run(
            "rearrangement --help",
            capture_output=True,
            shell=True,
            executable="/bin/bash",
            check=True,
        )
        self.assertTrue(result.stdout.decode().startswith("### Basic Usage"))


class TestRearrangementAlign(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(63036)

        # Write random references to temp .ref file. Write random correct directions to temp .direct file.
        _, self.ref_file = mkstemp(dir="test/test_rearr", suffix=".ref")
        _, self.direction_file = mkstemp(dir="test/test_rearr", suffix=".direct")
        with (
            open(self.ref_file, "w") as ref_fd,
            open(self.direction_file, "w") as direction_fd,
        ):
            for seg_num in rng.integers(1, 5, 100):
                for seg_idx in range(seg_num):
                    ref_len = rng.integers(50, 101)
                    ref = generate_random_DNA(ref_len, rng)
                    cut1 = rng.integers(0, 11)
                    cut2 = ref_len - rng.integers(0, 11)
                    sep = "\t" if seg_idx < seg_num - 1 else "\n"
                    _ = ref_fd.write(f"{cut1}\t{ref}\t{cut2}{sep}")
                    if seg_idx < seg_num - 1:
                        direction_type = "up" if rng.random() < 0.5 else "down"
                        direction_sep = "\t" if seg_idx < seg_num - 2 else ""
                        _ = direction_fd.write(f"{direction_type}{direction_sep}")
                direction_fd.write("\n")

        # Read random references into ref_lines.
        with open(self.ref_file, "r") as fd:
            ref_lines = []
            for line in fd:
                fields = line.strip().split()
                ref_line = {"cut1": [], "cut2": [], "ref": []}
                for i in range(0, len(fields), 3):
                    ref_line["cut1"].append(int(fields[i]))
                    ref_line["cut2"].append(int(fields[i + 2]))
                    ref_line["ref"].append(fields[i + 1])
                ref_lines.append(ref_line)

        # Write random query sequences to temp .post file.
        self.query_num = 1000
        _, self.post_file = mkstemp(dir="test/test_rearr", suffix=".post")
        with open(self.post_file, "w") as fd:
            for ref_id in rng.integers(0, len(ref_lines), self.query_num):
                ref_line = ref_lines[ref_id]
                refs, cut1s, cut2s = ref_line["ref"], ref_line["cut1"], ref_line["cut2"]
                query_segs = []
                for ref, cut1, cut2 in zip(refs, cut1s, cut2s):
                    query_segs.append(generate_random_DNA(rng.integers(4), rng))
                    ref_start = rng.integers(cut1 + 11)
                    ref_end = len(ref) - rng.integers(len(ref) - cut2 + 11)
                    query_seg = ref[ref_start:ref_end]
                    query_seg = SNP_DNA(query_seg, 0.02, rng)
                    query_seg = indel_DNA(query_seg, 0.02, rng)
                    query_segs.append(query_seg)
                    query_segs.append(generate_random_DNA(rng.integers(4), rng))
                _ = fd.write(
                    f"""{"".join(query_segs)}\t{rng.integers(100)}\t{ref_id}\n"""
                )

        _, self.alg_file = mkstemp(dir="test/test_rearr", suffix=".alg")

    def test_align(self):
        subprocess.run(
            f"""rearrangement < {self.post_file} 3< {self.ref_file} > {self.alg_file}""",
            shell=True,
            executable="/bin/bash",
            check=True,
        )
        self.assertTrue(
            filecmp.cmp(self.alg_file, "test/test_rearr/output.alg", shallow=False)
        )
        subprocess.run(
            f"""correct_micro_homology.awk -- {self.ref_file} {self.direction_file} < test/test_rearr/output.alg > {self.alg_file}.corrected""",
            shell=True,
            executable="/bin/bash",
            check=True,
        )
        self.assertTrue(
            filecmp.cmp(
                f"{self.alg_file}.corrected",
                "test/test_rearr/output.alg.corrected",
                shallow=False,
            )
        )

    def tearDown(self):
        os.remove(self.ref_file)
        os.remove(self.direction_file)
        os.remove(self.post_file)
        os.remove(self.alg_file)
        os.remove(f"{self.alg_file}.corrected")


if __name__ == "__main__":
    unittest.main()
