"""Regression tests covering verified P0, P1, and P2 defect fixes."""
import gzip
import hashlib
import importlib.util
from io import StringIO
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / 'scripts'


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    parent = str(Path(path).resolve().parent)
    sys.path.insert(0, parent)
    try:
        spec.loader.exec_module(module)
    finally:
        sys.path.pop(0)
    return module


def find_htslib():
    candidates = []
    for env_key in ('HTSLIB_PREFIX', 'CONDA_PREFIX'):
        if os.environ.get(env_key):
            candidates.append(Path(os.environ[env_key]))
    for tool in ('bcftools', 'tabix', 'bgzip'):
        hit = shutil.which(tool)
        if hit:
            candidates.append(Path(hit).resolve().parent.parent)
    for conda_root in (Path.home() / 'miniconda3/envs', Path.home() / 'mambaforge/envs', Path.home() / 'conda/envs'):
        if conda_root.is_dir():
            candidates.extend(sorted(conda_root.iterdir()))
    candidates.extend([
        Path(sys.executable).resolve().parent.parent,
        Path('/usr'),
        Path('/usr/local'),
    ])
    for prefix in candidates:
        hdr = prefix / 'include/htslib/vcf.h'
        lib_dir = prefix / 'lib'
        lib_candidates = list(lib_dir.glob('libhts.so*')) if lib_dir.is_dir() else []
        if hdr.is_file() and lib_candidates:
            return prefix / 'include', lib_dir
    return None, None


class P0GuardRegressions(unittest.TestCase):
    def test_reestimate_panel_execute_accepts_valid_resolved_output_dir(self):
        mod = load_module('reestimate_panel_reg', SCRIPTS / 'research/nuclear_ils/inference/reestimate_panel.py')
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            jobs_path = root / 'jobs.json'
            jobs_path.write_text('{}')
            freeze_path = root / 'freeze.json'
            files = {
                rel: mod.sha(mod.P / rel)
                for rel in (
                    'reestimate_panel.py',
                    'vendor/original_quartet_projector.py',
                    'vendor/engineering_parser.py',
                    'vendor/exec_verified_scope.py',
                )
            }
            freeze_path.write_text(json.dumps({'files': files}))
            # Output path resolves past the output-guard check and reaches prepare() on jobs.json.
            with self.assertRaises(KeyError):
                mod.execute(jobs_path, root / 'fresh_out', freeze_path, '2099-01-01T00:00:00+00:00')
            # Optional allowed_output_root is honored when explicitly configured in freeze.json.
            freeze_path.write_text(json.dumps({'files': files, 'allowed_output_root': str(root / 'other_root')}))
            with self.assertRaisesRegex(ValueError, 'Must use declared Linux project output'):
                mod.execute(jobs_path, root / 'fresh_out', freeze_path, '2099-01-01T00:00:00+00:00')

    def test_marker_structure_handles_missing_design_md(self):
        script = SCRIPTS / 'research/nuclear/marker_structure.py'
        self.assertFalse(script.with_name('DESIGN.md').exists())
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            screen = root / 'screen'
            screen.mkdir()
            (screen / 'RECEIPT.json').write_text(json.dumps({'state': 'INCOMPLETE'}))
            out = root / 'diag_out'
            res = subprocess.run(
                [sys.executable, str(script), '--screen-directory', str(screen), '--output', str(out)],
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(res.returncode, 0)
            self.assertNotIn('DESIGN.md', res.stderr)
            receipt = json.loads((out / 'RECEIPT.json').read_text())
            self.assertEqual(receipt.get('design_doc_status'), 'NOT_PRESENT_IN_PUBLIC_RELEASE')
            self.assertEqual(receipt.get('error_type'), 'AssertionError')


class Python310ShaRegressions(unittest.TestCase):
    def test_no_file_digest_calls_remain_in_codebase(self):
        offenders = []
        for folder in (SCRIPTS, REPO / 'workflow'):
            for py in folder.rglob('*.py'):
                if 'file_digest' in py.read_text():
                    offenders.append(str(py.relative_to(REPO)))
        self.assertEqual(offenders, [])

    def test_sha256_helpers_match_stdlib(self):
        with tempfile.TemporaryDirectory() as td:
            sample = Path(td) / 'payload.bin'
            payload = (b'Dioscorea-tenuipes-sha256-check\n' * 40000)
            sample.write_bytes(payload)
            expected = hashlib.sha256(payload).hexdigest()
            pop_cli = load_module('pop_cli_reg', SCRIPTS / 'research/population/historical/_population_cli.py')
            nuc_cli = load_module('nuc_cli_reg', SCRIPTS / 'research/nuclear/historical/_nuclear_cli.py')
            s44 = load_module('s44_reg', SCRIPTS / '44_prepare_relationship_panels.py')
            s50 = load_module('s50_reg', SCRIPTS / '50_probe_public_wgs.py')
            s53 = load_module('s53_reg', SCRIPTS / '53_run_influence_panels.py')
            self.assertEqual(pop_cli.sha256(sample), expected)
            self.assertEqual(nuc_cli.sha256(sample), expected)
            self.assertEqual(s44.sha256_file(sample), expected)
            self.assertEqual(s50.sha256_file(sample), expected)
            self.assertEqual(s53.sha256_file(sample), expected)


class ShellSafetyRegressions(unittest.TestCase):
    def test_02_combine_pass_reads_rejects_empty_and_combines_nonempty(self):
        script = SCRIPTS / '02_combine_pass_reads.sh'
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            empty_guppy = root / 'guppy_empty'
            (empty_guppy / 'pass').mkdir(parents=True)
            out_fq = root / 'combined.fastq.gz'
            bad = subprocess.run(['bash', str(script), str(empty_guppy), str(out_fq)], capture_output=True, text=True)
            self.assertNotEqual(bad.returncode, 0)
            self.assertFalse(out_fq.exists())

            ok_guppy = root / 'guppy_ok'
            (ok_guppy / 'pass').mkdir(parents=True)
            b1 = gzip.compress(b'@r1\nACGT\n+\nIIII\n')
            b2 = gzip.compress(b'@r2\nTGCA\n+\nIIII\n')
            (ok_guppy / 'pass/a.fastq.gz').write_bytes(b1)
            (ok_guppy / 'pass/b.fq.gz').write_bytes(b2)
            good = subprocess.run(['bash', str(script), str(ok_guppy), str(out_fq)], capture_output=True, text=True)
            self.assertEqual(good.returncode, 0, good.stderr)
            self.assertEqual(out_fq.read_bytes(), b1 + b2)

    def test_09_quast_empty_gff_does_not_shift_output_or_threads(self):
        script = SCRIPTS / '09_quast_assessment.sh'
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            bin_dir = root / 'bin'
            bin_dir.mkdir()
            recorded = root / 'quast_args.json'
            fake_quast = bin_dir / 'quast.py'
            fake_quast.write_text(
                f'#!{sys.executable}\nimport json, pathlib, sys\n'
                f'pathlib.Path({str(recorded)!r}).write_text(json.dumps(sys.argv[1:]))\n'
            )
            fake_quast.chmod(0o755)
            env = {**os.environ, 'PATH': f'{bin_dir}:{os.environ.get("PATH", "")}'}
            res = subprocess.run(
                ['bash', str(script), 'a1.fa', 'a2.fa', 'ref.fa', '', str(root / 'quast_out'), '12'],
                capture_output=True,
                text=True,
                env=env,
            )
            self.assertEqual(res.returncode, 0, res.stderr)
            argv = json.loads(recorded.read_text())
            self.assertIn('-r', argv)
            self.assertNotIn('-g', argv)
            self.assertEqual(argv[argv.index('-o') + 1], str(root / 'quast_out'))
            self.assertEqual(argv[argv.index('-t') + 1], '12')

    def test_12_rnaseq_trim_propagates_background_failure_and_rejects_empty(self):
        script = SCRIPTS / '12_rnaseq_trim_fastqc.sh'
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            empty_in = root / 'empty_in'
            empty_in.mkdir()
            r_empty = subprocess.run(
                ['bash', str(script), str(empty_in), str(root / 'trim0'), str(root / 'qc0'), 'adapters.fa', '2', '2'],
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(r_empty.returncode, 0)
            self.assertFalse((root / 'trim0').exists())

            rna_in = root / 'rna_in'
            rna_in.mkdir()
            for s in ('S1', 'S2'):
                (rna_in / f'{s}_1.fq.gz').write_bytes(gzip.compress(b'@r\nACGT\n+\nIIII\n'))
                (rna_in / f'{s}_2.fq.gz').write_bytes(gzip.compress(b'@r\nACGT\n+\nIIII\n'))
            bin_dir = root / 'bin'
            bin_dir.mkdir()
            # Fail on S2 while S1 succeeds: bare `wait` used to exit 0!
            (bin_dir / 'trimmomatic').write_text(
                f'#!{sys.executable}\nimport pathlib, sys\n'
                'if "S2_1.fq.gz" in " ".join(sys.argv): raise SystemExit(5)\n'
                'for p in sys.argv[8:12]: pathlib.Path(p).write_bytes(b"ok")\n'
            )
            (bin_dir / 'trimmomatic').chmod(0o755)
            (bin_dir / 'fastqc').write_text('#!/bin/sh\nexit 0\n')
            (bin_dir / 'fastqc').chmod(0o755)
            env = {**os.environ, 'PATH': f'{bin_dir}:{os.environ.get("PATH", "")}'}
            r_fail = subprocess.run(
                ['bash', str(script), str(rna_in), str(root / 'trim1'), str(root / 'qc1'), 'adapters.fa', '2', '2'],
                capture_output=True,
                text=True,
                env=env,
            )
            self.assertNotEqual(r_fail.returncode, 0)

    def test_21_and_22_shebangs_and_flags(self):
        for name in ('21_gatk_population_pipeline.sh', '22_population_pca_admixture.sh'):
            first_line = (SCRIPTS / name).read_text().splitlines()[0]
            self.assertEqual(first_line, '#!/usr/bin/env bash')
        s21 = (SCRIPTS / '21_gatk_population_pipeline.sh').read_text()
        self.assertEqual(s21.count('--allow-extra-chr'), 3)
        self.assertIn('--output-folder', s21)
        self.assertIn('--output-prefix', s21)
        s22 = (SCRIPTS / '22_population_pca_admixture.sh').read_text()
        self.assertIn('ADMIXTURE_DIR}/population_pruned.admixture.', s22)
        for name in ('18_novoplasty_chloroplast.sh', '19_novoplasty_mitochondria.sh'):
            self.assertIn('perl -S', (SCRIPTS / name).read_text())


class CComparatorRegressions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.exe = None
        inc, lib = find_htslib()
        if shutil.which('gcc') and inc is not None and lib is not None:
            exe = Path(cls.tmp.name) / 'compare_population_genotypes'
            subprocess.run(
                [
                    'gcc', '-O2', '-Wall', '-Wextra', '-Werror',
                    str(SCRIPTS / 'lib/compare_population_genotypes.c'),
                    f'-I{inc}', f'-L{lib}', f'-Wl,-rpath,{lib}', '-lhts',
                    '-o', str(exe),
                ],
                check=True,
            )
            cls.exe = exe
        elif os.environ.get('DTE_AUDIT_BINARY') and Path(os.environ['DTE_AUDIT_BINARY']).is_file():
            cls.exe = Path(os.environ['DTE_AUDIT_BINARY'])

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_duplicate_alias_and_malformed_dp_and_overlong_prefix_rejected(self):
        if self.exe is None:
            self.skipTest('gcc + htslib not available in this test environment')
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            hdr = (
                '##fileformat=VCFv4.2\n##contig=<ID=c,length=10>\n'
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
                '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
                '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n'
                '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'
            )
            # 1. Intra-VCF alias collision: Dte_S1_L001 and S1 both alias to "S1"
            (p / 'dup_a.vcf').write_text(hdr + 'Dte_S1_L001\tS1\nc\t1\t.\tA\tG\t30\tPASS\t.\tGT:DP:GQ\t0/1:10:30\t0/1:10:30\n')
            (p / 'dup_b.vcf').write_text(hdr + 'S1\tDte_S1_L001\nc\t1\t.\tA\tG\t30\tPASS\t.\tGT:DP:GQ\t0/1:10:30\t0/1:10:30\n')
            r_dup = subprocess.run([str(self.exe), str(p / 'dup_a.vcf'), str(p / 'dup_b.vcf'), str(p / 'dup')], capture_output=True, text=True)
            self.assertNotEqual(r_dup.returncode, 0)
            self.assertIn('Sample alias collision', r_dup.stderr)

            # 2. DP header type clash (Type=String causes bcf_get_format_int32 -> -2)
            bad_hdr = hdr.replace('ID=DP,Number=1,Type=Integer', 'ID=DP,Number=1,Type=String')
            (p / 'str_a.vcf').write_text(bad_hdr + 'S1\nc\t1\t.\tA\tG\t30\tPASS\t.\tGT:DP:GQ\t0/1:ten:30\n')
            (p / 'str_b.vcf').write_text(hdr + 'S1\nc\t1\t.\tA\tG\t30\tPASS\t.\tGT:DP:GQ\t0/1:10:30\n')
            r_dp = subprocess.run([str(self.exe), str(p / 'str_a.vcf'), str(p / 'str_b.vcf'), str(p / 'dp')], capture_output=True, text=True)
            self.assertNotEqual(r_dp.returncode, 0)
            self.assertIn('DP is malformed', r_dp.stderr)

            # 3. Overlong output prefix rejected cleanly via snprintf bounds check
            (p / 'ok_a.vcf').write_text(hdr + 'Dte_S1_L001\nc\t1\t.\tA\tG\t30\tPASS\t.\tGT:DP:GQ\t0/1:10:30\n')
            (p / 'ok_b.vcf').write_text(hdr + 'S1\nc\t1\t.\tA\tG\t30\tPASS\t.\tGT:DP:GQ\t0/1:10:30\n')
            r_long = subprocess.run([str(self.exe), str(p / 'ok_a.vcf'), str(p / 'ok_b.vcf'), str(p / ('x' * 4100))], capture_output=True, text=True)
            self.assertNotEqual(r_long.returncode, 0)
            self.assertIn('Output prefix path too long', r_long.stderr)

            # 4. Valid run succeeds
            r_ok = subprocess.run([str(self.exe), str(p / 'ok_a.vcf'), str(p / 'ok_b.vcf'), str(p / 'valid')], capture_output=True, text=True)
            self.assertEqual(r_ok.returncode, 0, r_ok.stderr)
            self.assertTrue(json.loads(r_ok.stdout)['complete'])


class PipelineAndPlastomeRegressions(unittest.TestCase):
    def test_49_king_zero_het_and_replicates_default(self):
        s49 = load_module('s49_reg', SCRIPTS / '49_summarize_validate.py')
        self.assertIsNone(s49.king_pair_kinship(np.array([0, 0, 2]), np.array([0, 1, 2])))
        self.assertAlmostEqual(s49.king_pair_kinship(np.array([1, 1, 0, 2]), np.array([1, 1, 0, 2])), 0.5)
        parsed_default = s49.parse_args(['--root', '/tmp/rel_root'])
        self.assertEqual(parsed_default.replicates, 100)
        parsed_custom = s49.parse_args(['--root', '/tmp/rel_root', '--replicates', '25'])
        self.assertEqual(parsed_custom.replicates, 25)
        help_res = subprocess.run([sys.executable, str(SCRIPTS / '49_summarize_validate.py'), '--help'], capture_output=True, text=True)
        self.assertEqual(help_res.returncode, 0, help_res.stderr)
        self.assertIn('--replicates', help_res.stdout)

    def test_24_zero_matched_contigs_aborts_without_zerodivision(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            hints = p / 'hints.gff'
            hints.write_text(
                'ctgA\tsrc\thint\t10\t20\t.\t+\t.\tgrp=Parent=t1;mult=3\n'
                'ctgA\tsrc\thint\t50\t60\t.\t+\t.\tgrp=Parent=t1;mult=3\n'
            )
            genome = p / 'genome.fa'
            genome.write_text('>other_contig\n' + 'ACGT' * 50 + '\n')
            res = subprocess.run([sys.executable, str(SCRIPTS / '24_repair_stringtie_hints.py'), str(hints), str(genome), str(p)], capture_output=True, text=True)
            self.assertNotEqual(res.returncode, 0)
            self.assertNotIn('ZeroDivisionError', res.stderr)
            self.assertIn('ABORT', res.stderr)

    def test_34_read_pca_handles_nonpositive_eigenvalues(self):
        s34 = load_module('s34_reg', SCRIPTS / '34_summarize_population_results.py')
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            (p / 'pca.eigenvec').write_text('FID IID PC1 PC2\n0 s1 0.0 0.0\n0 s2 0.0 0.0\n')
            (p / 'pca.eigenval').write_text('0.0\n-0.5\n')
            _, pct = s34.read_pca(p)
            self.assertTrue(np.isfinite(pct).all())
            self.assertEqual(pct.tolist(), [0.0, 0.0])

    @unittest.skipUnless(importlib.util.find_spec('pysam'), 'pysam is required')
    def test_31_handles_small_reference_zero_variants_and_single_sample(self):
        import pysam
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            (p / 'tiny.fai').write_text('c\t200\t0\t0\t0\n')
            hdr = (
                '##fileformat=VCFv4.2\n##contig=<ID=c,length=200>\n'
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
                '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
                '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n'
                '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n'
                '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tONLY_ONE\n'
            )
            (p / 'empty.vcf').write_text(hdr)
            pysam.tabix_compress(str(p / 'empty.vcf'), str(p / 'empty.vcf.gz'))
            pysam.tabix_index(str(p / 'empty.vcf.gz'), preset='vcf')
            res = subprocess.run(
                [sys.executable, str(SCRIPTS / '31_diagnose_population_samples.py'), '--vcf', str(p / 'empty.vcf.gz'), '--fai', str(p / 'tiny.fai'), '--out', str(p / 'out')],
                capture_output=True,
                text=True,
            )
            self.assertEqual(res.returncode, 0, res.stderr)
            summary = json.loads((p / 'out/summary.json').read_text())
            self.assertEqual(summary['records'], 0)
            self.assertEqual(len(summary['samples']), 1)

    @unittest.skipUnless(importlib.util.find_spec('Bio'), 'biopython is required')
    def test_plastome_40_42_43_region_circular_and_codon_start(self):
        from Bio.Seq import Seq
        from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
        s40 = load_module('s40_reg', SCRIPTS / '40_annotate_plastome.py')
        s42 = load_module('s42_reg', SCRIPTS / '42_refine_plastome_annotation.py')
        s43 = load_module('s43_reg', SCRIPTS / '43_verify_plastome_annotation.py')

        # 40: terminal boundary s == len(seq) and plastome > 153650
        self.assertEqual(s40.plastome_region(153650, 153650), 'IR2')
        self.assertEqual(s40.plastome_region(159999, 160000), 'IR2')
        self.assertEqual(s40.plastome_region(160000, 160000), 'IR2')

        # 42: circular wrap when minus-strand s < 30 or plus-strand e + 30 > seq_len
        seq = Seq('AAACCCGGGTTT')  # length 12
        minus_wrap = s42.circular_3prime_location(2, 8, 10, -1, len(seq))
        self.assertIsInstance(minus_wrap, CompoundLocation)
        self.assertEqual(str(minus_wrap.extract(seq)), 'CCGGGTTTAA')
        plus_wrap = s42.circular_3prime_location(8, 10, 6, 1, len(seq))
        self.assertIsInstance(plus_wrap, CompoundLocation)
        self.assertEqual(str(plus_wrap.extract(seq)), 'GTTTAA')

        # 43: codon_start = 2 and 3 verification across multi-part CDS
        rec_seq = Seq('AATGAAAGGGTAA')  # offset 1 -> ATGAAAGGGTAA -> MKG
        feat = SeqFeature(
            CompoundLocation([FeatureLocation(0, 5, strand=1), FeatureLocation(5, 13, strand=1)]),
            type='CDS',
            qualifiers={'codon_start': ['2'], 'transl_table': ['11']},
        )
        gff_rows = [
            ['cp', 'src', 'CDS', '1', '5', '.', '+', '1', 'ID=f1'],
            ['cp', 'src', 'CDS', '6', '13', '.', '+', str((1 - 5) % 3), 'ID=f1'],
        ]
        s43.verify_cds_feature(feat, rec_seq, Seq('ATGAAAGGGTAA'), Seq('MKG'), gff_rows)


class ResearchAndPortabilityRegressions(unittest.TestCase):
    @unittest.skipUnless(importlib.util.find_spec('Bio'), 'biopython is required')
    def test_audit_iqtree_gcf_handles_bifurcating_degree2_root(self):
        from Bio import Phylo
        gcf = load_module('gcf_reg', SCRIPTS / 'research/nuclear/audit_iqtree_gcf.py')
        rooted = Phylo.read(StringIO('((A:0.1,B:0.1)15:0.1,(C:0.1,D:0.1):0.1);'), 'newick')
        ids = gcf.extract_branch_ids(rooted)
        self.assertEqual(ids, {'15': frozenset({'A', 'B'})})

    @unittest.skipUnless(importlib.util.find_spec('Bio'), 'biopython is required')
    def test_miniprot_and_busco_stop_counting_keep_leading_and_penultimate_stops(self):
        stops_mod = load_module('stops_reg', SCRIPTS / 'research/nuclear/audit_miniprot_stops.py')
        busco_mod = load_module('busco_reg', SCRIPTS / 'research/nuclear/build_busco_matrices.py')
        with tempfile.TemporaryDirectory() as td:
            run = Path(td)
            seqdir = run / 'run_embryophyta_odb10/busco_sequences/single_copy_busco_sequences'
            seqdir.mkdir(parents=True)
            (run / 'logs').mkdir()
            (run / 'short_summary.specific.embryophyta_odb10.json').write_text('{"results":{}}')
            # Marker 1: codon-1 stop (*M...*); Marker 2: penultimate stop (M...**); Marker 3: normal terminal stop (M...*)
            cases = [
                ('1at3193', 'm1|ctg:1-180|+', '*M' + 'A' * 58 + '*'),
                ('2at3193', 'm2|ctg:201-380|+', 'M' + 'A' * 58 + '**'),
                ('3at3193', 'm3|ctg:401-580|+', 'M' + 'A' * 59 + '*'),
            ]
            paf_lines = []
            for marker, gid, raw_seq in cases:
                (seqdir / f'{marker}.faa').write_text(f'>{gid}\n{raw_seq}\n')
                prefix = gid.split('|')[0]
                coords = gid.split('|')[1].split(':')[1].split('-')
                paf_lines.append(f'##PAF\t{prefix}\t60\t0\t60\t+\tctg\t1000\t{coords[0]}\t{coords[1]}\t180\t180\t60\n')
                paf_lines.append(f'##STA\t{raw_seq}\n')
            (run / 'logs/miniprot_align_embryophyta_odb10_out.log').write_text(''.join(paf_lines))
            audit = stops_mod.audit(run)
            by_marker = {r['marker']: r['internal_stop_codons'] for r in audit['records']}
            self.assertEqual(by_marker, {'1at3193': 1, '2at3193': 1, '3at3193': 0})
            self.assertEqual(audit['excluded_markers'], ['1at3193', '2at3193'])

            # Also check direct sequence audit in build_busco_matrices (transcriptome mode)
            trun = Path(td) / 'transcriptome_run'
            tseq = trun / 'run_embryophyta_odb10/busco_sequences/single_copy_busco_sequences'
            tseq.mkdir(parents=True)
            (trun / 'short_summary.json').write_text('{"results":{}}')
            rows = ['# Busco id\tStatus\tSequence']
            rows.append('1at3193\tComplete\tp1')
            rows.append('2at3193\tComplete\tp2')
            for i in range(3, 1615):
                rows.append(f'{i}at3193\tMissing')
            (trun / 'run_embryophyta_odb10/full_table.tsv').write_text('\n'.join(rows) + '\n')
            (tseq / '1at3193.faa').write_text('>p1\n' + 'M' + 'A' * 58 + '**\n')
            (tseq / '2at3193.faa').write_text('>p2\n' + 'M' + 'A' * 59 + '*\n')
            usable, meta = busco_mod.read_busco(trun)
            reasons = {r['marker']: r['excluded_reason'] for r in meta['sequence_audit']}
            self.assertEqual(reasons['1at3193'], 'internal_stop')
            self.assertIsNone(reasons['2at3193'])
            self.assertEqual( set(usable), {'2at3193'})

    def test_portable_help_works_without_biopython_and_subset_reconciled(self):
        for rel in ('research/nuclear/historical/prepare_loci.py', 'research/nuclear/historical/run_nuclear_main.py'):
            code = (
                'import builtins, runpy, sys\n'
                'orig = builtins.__import__\n'
                'def block_bio(name, *a, **kw):\n'
                '    if name == "Bio" or name.startswith("Bio."): raise ModuleNotFoundError("No module named Bio")\n'
                '    return orig(name, *a, **kw)\n'
                'builtins.__import__ = block_bio\n'
                f'sys.argv = [{str(SCRIPTS / rel)!r}, "--help"]\n'
                f'runpy.run_path({str(SCRIPTS / rel)!r}, run_name="__main__")\n'
            )
            res = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True)
            self.assertEqual(res.returncode, 0, res.stderr)
            self.assertIn('--config', res.stdout)

        exp = load_module('exp_trees_reg', SCRIPTS / 'research/chloroplast/historical/run_expanded_trees.py')
        self.assertEqual(exp.selected(None), ['Mie1', 'Yuga', 'Utsu'])
        self.assertEqual(exp.selected('Mie1,Utsu'), ['Mie1', 'Utsu'])
        with self.assertRaises(ValueError):
            exp.selected('invalid')

    def test_portability_docs_snakemake_and_tool_resolution(self):
        readme = (REPO / 'workflow/portable/README.md').read_text()
        self.assertIn('config/portable/nuclear_loci.json', readme)
        self.assertNotIn('nuclear_prepare_loci.json', readme)
        self.assertTrue((REPO / 'config/portable/nuclear_loci.json').is_file())

        asm_smk = (REPO / 'workflow/rules/assembly.smk').read_text()
        self.assertIn('docs/LIMITATIONS.md', asm_smk)
        self.assertNotIn('PLASTOME_ANNOTATION_INDEL_2026-09-14.md', asm_smk)
        self.assertIn('if AC.get("quast_reference_fa") and AC.get("quast_reference_gff"):', asm_smk)
        self.assertIn('max(1, AT["repeatmasker"] // 4)', asm_smk)

        sim_text = (SCRIPTS / 'research/nuclear_ils/simulator/simulate_panel.py').read_text()
        self.assertNotIn("startswith('/home/')", sim_text)

        ext = load_module('ext_panel_reg', SCRIPTS / 'research/population/extract_original_panel.py')
        pl_diag = load_module('pl_diag_reg', SCRIPTS / 'research/population/pl_diagnostic.py')
        resolved_py = ext.resolve_tool(Path(sys.executable).name if shutil.which(Path(sys.executable).name) else sys.executable)
        self.assertTrue(Path(resolved_py).is_file())
        self.assertTrue(Path(pl_diag.resolve_tool(sys.executable)).is_file())

    def test_provenance_manifests_match_tracked_files(self):
        import csv
        smap = json.loads((REPO / 'workflow/research/SOURCE_MAP.json').read_text())
        for entry in smap['files']:
            actual = hashlib.sha256((REPO / entry['destination']).read_bytes()).hexdigest()
            self.assertEqual(actual, entry['output_sha256'], entry['destination'])
        with (REPO / 'workflow/research/SOURCE_MAP.csv').open(newline='') as fh:
            for row in csv.DictReader(fh):
                actual = hashlib.sha256((REPO / row['destination']).read_bytes()).hexdigest()
                self.assertEqual(actual, row['output_sha256'], row['destination'])
        pstages = json.loads((REPO / 'workflow/research/PORTABLE_STAGES.json').read_text())
        for helper in pstages['tracked_helpers']:
            actual = hashlib.sha256((REPO / helper['path']).read_bytes()).hexdigest()
            self.assertEqual(actual, helper['sha256'], helper['path'])
        pca = json.loads((REPO / 'docs/provenance/portable_code_audit.json').read_text())
        for item in pca['scripts']:
            actual = hashlib.sha256((REPO / item['script']).read_bytes()).hexdigest()
            self.assertEqual(actual, item['current_sha256'], item['script'])


if __name__ == '__main__':
    unittest.main()
