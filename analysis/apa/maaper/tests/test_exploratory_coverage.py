"""Exercise portable extraction with synthetic indexed alignment records."""
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from exploratory_coverage import extract
from sequence_qc import rows


class SyntheticBam:
    mapped = 2000000
    unmapped = 0
    header = SimpleNamespace(to_dict=lambda: {"HD": {"SO": "coordinate"}})

    def __init__(self, path, require_index):
        if not require_index:
            raise ValueError("Expected indexed fetch")

    def __enter__(self):
        return self

    def __exit__(self, *args):
        pass

    def get_reference_length(self, chrom):
        return 5000

    def fetch(self, chrom, start, end):
        for reverse in (False, True):
            blocks = [(999, 1001), (1004, 1005)] if reverse else [(999, 1000)]
            yield SimpleNamespace(is_reverse=reverse, get_blocks=lambda: blocks)


class CoverageTest(unittest.TestCase):
    def test_portable_extraction(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = root / "exploratory"
            out.mkdir()
            (root / "qc").mkdir()
            bams = [root / f"{day}_{rep}.bam" for day in ("D1", "D3") for rep in "ABC"]
            for path in bams:
                path.touch()
            qc = root / "qc/bam_qc.tsv"
            qc.write_text("sample\tunique_primary\n" +
                          "".join(f"{p.stem}\t2000000\n" for p in bams))
            (out / "exploratory_selected_loci.tsv").write_text(
                "gene_id\tchrom\tstrand\tproximal\tdistal\n"
                "g1\tchr1\t-\t1200\t1000\n"
                "g2\tchr1\t+\t1000\t1200\n")
            with patch.dict(sys.modules, pysam=SimpleNamespace(AlignmentFile=SyntheticBam)):
                extract(root, bams)
                path = out / "coverage.tsv"
                records = list(rows(path))
                self.assertEqual(len(records), 2 * 6 * 1001)
                for gene, lo, hi, nonzero in [
                    ("g1", 800, 1800, {1000, 1001, 1005}),
                    ("g2", 400, 1400, {1000}),
                ]:
                    for bam in bams:
                        values = {int(r["position"]): float(r["cpm"]) for r in records
                                  if r["gene_id"] == gene and r["sample"] == bam.stem}
                        self.assertEqual(set(values), set(range(lo, hi + 1)))
                        self.assertEqual({k: v for k, v in values.items() if v},
                                         dict.fromkeys(nonzero, 0.5))
                events = (out / "exploratory_selected_loci.tsv").read_text().splitlines()
                (out / "exploratory_events.tsv").write_text(
                    events[0] + "\tselected\n" + "".join(row + "\tTRUE\n" for row in events[1:]))
                extract(root, bams, diagnostics=True)
                diagnostic = list(rows(out / "diagnostic_coverage.tsv"))
                self.assertEqual(len(diagnostic), len(records))
                self.assertEqual([r.pop("read_starts") for r in diagnostic],
                                 ["1" if int(r["position"]) == (1005 if r["strand"] == "-" else 1000)
                                  else "0" for r in records])
                self.assertEqual(diagnostic, records)
                qc.write_text(qc.read_text().replace("2000000", "1999999"))
                with self.assertRaisesRegex(ValueError, "retained count"):
                    extract(root, bams)
                self.assertEqual(list(rows(path)), records)


if __name__ == "__main__":
    unittest.main()
