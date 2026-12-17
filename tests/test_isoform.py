"""Isoform check: parsing, classification, differences and junction support."""

from importlib.util import find_spec
import gzip
import json
import unittest

import fixture_catalog as fx
from junctionatlas import JunctionAtlas, Query, QueryError
from junctionatlas import isoform as iso

GTF_ROW = 'chr1\tx\texon\t{}\t{}\t.\t-\t.\tgene_id "G"; transcript_id "{}";'


def parse(text, fmt="auto"):
    models, warnings, used = iso.parse(text, fmt)
    return models, warnings, used


class ParseTests(unittest.TestCase):
    def test_gtf_groups_exons_by_transcript_and_sorts_them(self):
        text = "\n".join(
            [GTF_ROW.format(201, 400, "a"), GTF_ROW.format(50, 99, "a"), GTF_ROW.format(50, 400, "b")]
        )
        models, _, used = parse(text)
        self.assertEqual(used, "gtf")
        self.assertEqual([m["name"] for m in models], ["a", "b"])
        self.assertEqual(models[0]["exons"], [(50, 99), (201, 400)])
        self.assertEqual(models[0]["introns"], [(100, 200)])
        self.assertEqual(models[1]["introns"], [])

    def test_gff3_parents_and_names(self):
        text = (
            "##gff-version 3\n"
            "1\tx\tmRNA\t50\t400\t.\t-\t.\tID=tx1;Name=iso-one\n"
            "1\tx\texon\t50\t99\t.\t-\t.\tParent=tx1\n"
            "1\tx\texon\t201\t400\t.\t-\t.\tParent=tx1\n"
        )
        models, _, used = parse(text)
        self.assertEqual(used, "gff3")
        self.assertEqual(models[0]["name"], "iso-one (tx1)")
        self.assertEqual(models[0]["chrom"], "chr1")
        self.assertEqual(models[0]["introns"], [(100, 200)])

    def test_cds_is_used_only_without_exons(self):
        text = (
            "chr1\tx\tCDS\t50\t99\t.\t+\t0\ttranscript_id \"c\";\n"
            "chr1\tx\tCDS\t201\t300\t.\t+\t0\ttranscript_id \"c\";\n"
        )
        models, warnings, _ = parse(text)
        self.assertEqual(models[0]["introns"], [(100, 200)])
        self.assertTrue(any("CDS" in w for w in warnings))

    def test_bed12_is_converted_from_zero_based(self):
        models, _, used = parse("chr1\t49\t400\tb\t0\t-\t49\t400\t0\t2\t50,200,\t0,151,")
        self.assertEqual(used, "bed")
        self.assertEqual(models[0]["exons"], [(50, 99), (201, 400)])
        with self.assertRaisesRegex(QueryError, "chromEnd"):
            parse("chr1\t49\t401\tb\t0\t-\t49\t400\t0\t2\t50,200,\t0,151,")

    def test_bed6_lines_sharing_a_name_form_one_model(self):
        models, _, _ = parse("chr1\t49\t99\tm\t0\t-\nchr1\t200\t400\tm\t0\t-\nchr1\t10\t20\tn\t0\t+")
        self.assertEqual([m["name"] for m in models], ["m", "n"])
        self.assertEqual(models[0]["introns"], [(100, 200)])

    def test_exon_lists_and_junction_lists(self):
        models, _, used = parse("iso chr1:50-99,201-400 (-)\n>pair\nchr1:100-200:-\nchr1:401-450:-")
        self.assertEqual(used, "text")
        self.assertEqual(models[0]["name"], "iso")
        self.assertEqual(models[0]["strand"], "-")
        self.assertTrue(models[0]["ends_known"])
        self.assertEqual(models[1]["name"], "pair")
        self.assertEqual(models[1]["introns"], [(100, 200), (401, 450)])
        self.assertFalse(models[1]["ends_known"])
        # The implied internal exon lies between the two junctions.
        self.assertEqual(models[1]["exons"][1], (201, 400))

    def test_overlapping_junctions_are_a_set_not_a_chain(self):
        models, warnings, _ = parse("chr1:100-200:-\nchr1:100-250:-")
        self.assertFalse(models[0]["chain"])
        self.assertTrue(warnings)

    def test_short_gaps_are_not_introns(self):
        models, warnings, _ = parse("x chr1:50-99,110-200,301-400 (+)")
        self.assertEqual(models[0]["exons"], [(50, 200), (301, 400)])
        self.assertTrue(any("alignment gap" in w for w in warnings))

    def test_rejections(self):
        with self.assertRaises(QueryError):
            parse("hello world")
        with self.assertRaises(QueryError):
            parse("")
        many = "\n".join(f"m{i} chr1:{100 + i}-{150 + i},{300 + i}-{400 + i} (+)" for i in range(26))
        with self.assertRaisesRegex(QueryError, "25"):
            parse(many)
        with self.assertRaisesRegex(QueryError, "2 Mb"):
            parse("x chr1:1-10,3000000-3000010 (+)")
        with self.assertRaisesRegex(QueryError, "GTF"):
            iso.parse("x", "vcf")

    def test_decode_accepts_gzip_and_rejects_binary(self):
        text = "iso chr1:50-99,201-400 (-)"
        self.assertEqual(iso.decode(gzip.compress(text.encode())), text)
        with self.assertRaises(QueryError):
            iso.decode(b"\xff\xfe\x00bad")


def ref(tid, exons, strand="-", gene="G"):
    exons = [tuple(e) for e in exons]
    return dict(
        transcript_id=tid,
        gene_id=gene,
        symbol=gene,
        strand=strand,
        exons=exons,
        introns=[(a[1] + 1, b[0] - 1) for a, b in zip(exons, exons[1:])],
        lo=exons[0][0],
        hi=exons[-1][1],
        gene_lo=exons[0][0],
        gene_hi=exons[-1][1],
    )


def model(exons, strand="-"):
    m, _ = iso.build_model(dict(name="m", chrom="chr1", strand=strand, kind="exons", blocks=exons))
    return m


def sites(m, known_lo, known_hi):
    """Annotations as locus.annotate would produce on the minus strand."""
    out = []
    for lo, hi in m["introns"]:
        out.append(dict(donor_known=hi in known_hi, acceptor_known=lo in known_lo))
    return out


class ClassifyTests(unittest.TestCase):
    REF = ref("T1", [(100, 200), (300, 400), (500, 600), (700, 800)])

    def known(self):
        lo = {i[0] for i in self.REF["introns"]}
        hi = {i[1] for i in self.REF["introns"]}
        return lo, hi

    def run_case(self, exons):
        m = model(exons)
        klass, closest = iso.classify(m, sites(m, *self.known()), [self.REF], {"G"})
        return klass, closest, [e["text"] for e in iso.differences(m, closest, [self.REF])]

    def test_full_and_incomplete_matches(self):
        klass, closest, events = self.run_case([(90, 200), (300, 400), (500, 600), (700, 800)])
        self.assertEqual((klass, closest["transcript_id"]), ("FSM", "T1"))
        # Minus strand: the 5' end is the right-hand end, the 3' end the left.
        self.assertEqual(events, ["3′ end 10 bp longer"])
        klass, _, events = self.run_case([(300, 400), (500, 600), (700, 800)])
        self.assertEqual(klass, "ISM")
        self.assertEqual(events, ["Covers introns 1–2 of 3 (a fragment)"])

    def test_exon_skipping_is_novel_in_catalog(self):
        klass, _, events = self.run_case([(100, 200), (300, 400), (700, 800)])
        self.assertEqual(klass, "NIC")
        self.assertEqual(events, ["Skips exon 2 (500–600, 101 bp)"])

    def test_alternative_site_and_new_exon_are_not_in_catalog(self):
        klass, _, events = self.run_case([(100, 200), (300, 400), (500, 650), (700, 800)])
        self.assertEqual(klass, "NNC")
        # Minus strand: the lo end of intron 601-699 is its acceptor; 651 lies 50 bp upstream.
        self.assertEqual(events, ["Alternative 3′ splice site (acceptor) of intron 1: 50 bp upstream"])
        klass, _, events = self.run_case([(100, 200), (300, 400), (500, 600), (650, 800)])
        self.assertEqual(events, ["Alternative 5′ splice site (donor) of intron 1: 50 bp downstream"])
        klass, _, events = self.run_case([(100, 200), (300, 400), (440, 460), (500, 600), (700, 800)])
        self.assertEqual(klass, "NNC")
        self.assertIn("New exon 440–460 (21 bp; keeps the reading frame if coding)", events)

    def test_retained_intron_and_other_strand(self):
        m = model([(100, 200), (300, 600), (700, 800)])
        klass, closest = iso.classify(m, sites(m, *self.known()), [self.REF], {"G"})
        self.assertIn("Retains intron 2 (99 bp)", [e["text"] for e in iso.differences(m, closest, [self.REF])])
        anti = model([(100, 200), (300, 400)], strand="+")
        self.assertEqual(iso.classify(anti, [dict(donor_known=False, acceptor_known=False)], [self.REF], set())[0], "antisense")
        lone = model([(5000, 5100), (5300, 5400)])
        self.assertEqual(iso.classify(lone, [dict(donor_known=False, acceptor_known=False)], [self.REF], set())[0], "intergenic")


class SupportTests(unittest.TestCase):
    """ALPHA (minus) has one intron, chr1:100-200 = junction J; left250 is chr1:100-250.

    Eligible bulk runs: rails 1,2,3,4,6,7,8 (5 has junction_count 0). With min_reads 4,
    J is in rails 1, 2 and 4; left250 is in rails 1, 2 and 3.
    """

    @classmethod
    def setUpClass(cls):
        cls.config = fx.make_catalog(cls.addClassCleanup)
        cls.atlas = JunctionAtlas(cls.config)

    def check(self, text, **kw):
        q = Query.from_params({"q": "isoform", "compare": "", **kw.pop("params", {})})
        return self.atlas.isoform(text, q, **kw)

    def test_full_match_counts_runs(self):
        r = self.check("fsm chr1:50-99,201-400 (-)")
        t = r["transcripts"][0]
        self.assertEqual(t["cls"], "FSM")
        self.assertEqual(t["closest"]["transcript_id"], "ENST000001.1")
        self.assertEqual(r["cohorts"][0]["eligible"], 7)
        s = t["support"][0]
        self.assertEqual(s["all_runs"], 3)
        self.assertIsNone(s["novel_runs"])
        self.assertEqual(s["histogram"], [4, 3])
        self.assertEqual(t["introns"][0]["tracks"][0]["runs"], 3)
        self.assertEqual({g["label"]: g["full_runs"] for g in s["groups"]}, {"SRPA": 2, "SRPB": 1})

    def test_new_donor_is_counted_as_novel(self):
        t = self.check("nnc chr1:50-99,251-400 (-)")["transcripts"][0]
        self.assertEqual(t["cls"], "NNC")
        self.assertEqual(t["new_sites"], 1)
        self.assertEqual(t["support"][0]["novel_runs"], 3)
        self.assertTrue(t["introns"][0]["novel"])
        self.assertEqual(t["introns"][0]["reference"], "one site")
        self.assertEqual(t["introns"][0]["left_motif"], "CT")

    def test_strand_inference_tolerance_and_comparison(self):
        t = self.check("chr1:100-200")["transcripts"][0]
        self.assertEqual(t["strand"], "-")
        self.assertTrue(any("inferred" in w for w in t["warnings"]))
        snapped = self.check("x chr1:50-99,249-400 (-)", tolerance=2)["transcripts"][0]
        self.assertEqual(snapped["introns"][0]["key"], "chr1:100-250:-")
        self.assertEqual(snapped["introns"][0]["shifted_from"], [100, 248])
        exact = self.check("x chr1:50-99,249-400 (-)")["transcripts"][0]
        self.assertEqual(exact["support"][0]["novel_runs"], 0)
        both = self.check("x chr1:50-99,201-400 (-)", params={"compare": "gtex"})
        self.assertEqual([c["cohort"] for c in both["cohorts"]], ["bulk", "gtex"])
        # GTEx: J has 20 reads in record 1 and 3 in record 2; only record 1 qualifies.
        self.assertEqual(both["transcripts"][0]["support"][1]["all_runs"], 1)
        with self.assertRaises(QueryError):
            self.check("x chr1:50-99,201-400 (-)", tolerance=50)

    def test_bug_regressions_gff3_quotes_gtf_label_strandless_and_snap_rollback(self):
        # GFF3 with quoted Note attribute should still auto-detect as GFF3.
        gff3 = (
            'chr1\tsrc\texon\t50\t99\t.\t-\t.\tID=e1;Parent=tx1;Note="isoform 1"\n'
            'chr1\tsrc\texon\t201\t400\t.\t-\t.\tID=e2;Parent=tx1;Note="isoform 1"\n'
        )
        models, _, used = iso.parse(gff3, "auto")
        self.assertEqual(used, "gff3")
        self.assertEqual(len(models), 1)

        # GTF exon-only rows should preserve transcript_name as label.
        gtf = (
            'chr1\tsrc\texon\t50\t99\t.\t-\t.\tgene_id "G1"; transcript_id "T1"; transcript_name "MY-TX";\n'
            'chr1\tsrc\texon\t201\t400\t.\t-\t.\tgene_id "G1"; transcript_id "T1"; transcript_name "MY-TX";\n'
        )
        models, _, used = iso.parse(gtf, "auto")
        self.assertEqual(used, "gtf")
        self.assertEqual(models[0]["name"], "MY-TX (T1)")

        # Unstranded model overlapping a gene must not be classified as antisense.
        strandless = iso.build_model(
            dict(name="u", chrom="chr1", strand=".", kind="exons", blocks=[(50, 99), (201, 400)])
        )[0]
        refs = [dict(transcript_id="R1", gene_id="G1", symbol="SYM", strand="-", gene_lo=1, gene_hi=500, lo=50, hi=400, exons=[(50, 99), (201, 400)], introns=[(100, 200)])]
        klass, _ = iso.classify(strandless, [dict(donor_known=None, acceptor_known=None)], refs, set())
        self.assertEqual(klass, "genic")

        # Snap rollback: if snapping would collapse a flanking exon, model introns must stay untouched.
        tiny_exon = self.check("x chr1:50-99,249-250 (-)", tolerance=2)["transcripts"][0]
        self.assertEqual(tiny_exon["introns"][0]["lo"], 100)
        self.assertEqual(tiny_exon["introns"][0]["hi"], 248)
        self.assertIsNone(tiny_exon["introns"][0]["shifted_from"])
        self.assertEqual(tiny_exon["exons"], [[50, 99], [249, 250]])


@unittest.skipUnless(find_spec("django"), "requires JunctionAtlas[web]")
class IsoformViewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import tempfile
        from pathlib import Path

        import django
        from django.conf import settings

        cls.config = fx.make_catalog(cls.addClassCleanup)
        directory = tempfile.TemporaryDirectory()
        cls.addClassCleanup(directory.cleanup)
        toml = Path(directory.name) / "ja.toml"
        toml.write_text("\n".join(f"{k} = {json.dumps(v)}" for k, v in cls.config.items()) + "\n")
        if not settings.configured:
            settings.configure(DEBUG=False)
            django.setup()
        from django.test import override_settings

        override = override_settings(JUNCTIONATLAS_CONFIG=str(toml))
        override.enable()
        cls.addClassCleanup(override.disable)

    def post(self, data):
        from django.test import RequestFactory
        from junctionatlas.web import views

        return views.isoform(RequestFactory().post("/", data))

    def test_text_upload_errors_and_method(self):
        from django.core.files.uploadedfile import SimpleUploadedFile
        from django.test import RequestFactory
        from junctionatlas.web import views

        ok = self.post({"text": "a chr1:50-99,201-400 (-)", "compare": "", "tolerance": "0"})
        self.assertEqual(ok.status_code, 200)
        self.assertEqual(json.loads(ok.content)["transcripts"][0]["cls"], "FSM")
        upload = SimpleUploadedFile("m.gtf.gz", gzip.compress(
            "\n".join([GTF_ROW.format(50, 99, "u"), GTF_ROW.format(251, 400, "u")]).encode()))
        res = self.post({"file": upload, "compare": ""})
        self.assertEqual(json.loads(res.content)["transcripts"][0]["cls"], "NNC")
        bad = self.post({"text": "nonsense", "compare": ""})
        self.assertEqual(bad.status_code, 400)
        self.assertIn("Line 1", json.loads(bad.content)["error"])
        self.assertEqual(views.isoform(RequestFactory().get("/")).status_code, 405)


if __name__ == "__main__":
    unittest.main()
