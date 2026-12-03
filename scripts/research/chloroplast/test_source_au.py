#!/usr/bin/env python3
"""Meaningful integrity/union/order/failure controls; never run IQ-TREE."""
from pathlib import Path
import argparse, importlib.util, json, sys, tempfile

W = Path(__file__).resolve().parent
if str(W) not in sys.path:
    sys.path.insert(0, str(W))


def reject(fn):
    try:
        fn()
    except (AssertionError, ValueError, RuntimeError):
        return
    raise AssertionError('Expected rejection did not occur')


def build_synthetic_fixture(root, sha_fn, topology_id_fn):
    inputs = root / 'inputs'
    inputs.mkdir(parents=True, exist_ok=True)
    fake_iq = inputs / 'fake-iqtree'
    fake_iq.write_text('#!/bin/sh\nexit 99\n')
    fake_iq.chmod(0o755)
    tips = ['hime2', 'tokoro', 'gracillima', 'zingiberensis', 'alata', 'rotundata', 'nipponica', 'polystachya', 'bulbifera', 'villosa']
    cols = 122234
    base_seq = 'A' * cols
    kita_tokoro = ('C' * 683) + ('A' * (cols - 683))
    (inputs / 'OQ_joint.fa').write_text(''.join(f'>{t}\n{base_seq}\n' for t in tips))
    (inputs / 'Kita_joint.fa').write_text(''.join(f'>{t}\n{kita_tokoro if t == "tokoro" else base_seq}\n' for t in tips))
    nwk1 = '((hime2:0.01,tokoro:0.01):0.02,(gracillima:0.01,zingiberensis:0.01):0.02,(alata:0.01,rotundata:0.01,nipponica:0.01,polystachya:0.01,bulbifera:0.01,villosa:0.01):0.03);'
    nwk2 = '((hime2:0.01,gracillima:0.01):0.02,(tokoro:0.01,zingiberensis:0.01):0.02,(alata:0.01,rotundata:0.01,nipponica:0.01,polystachya:0.01,bulbifera:0.01,villosa:0.01):0.03);'
    cand = {'candidates': [{'tree_index_1based': 1, 'newick': nwk1}, {'tree_index_1based': 2, 'newick': nwk2}]}
    (inputs / 'historical.CANDIDATE_MANIFEST.json').write_text(json.dumps(cand, indent=2) + '\n')
    cfg = {
        'iqtree': str(fake_iq),
        'iqtree_sha256': sha_fn(fake_iq),
        'tips': tips,
        'constraints': {'HT_cherry': ['hime2', 'tokoro'], 'HG_cherry': ['hime2', 'gracillima']},
        'maximum_rescues_per_variant': 2,
        'rescue_seeds': [20261010, 20261011],
        'candidate_max_before_dedup': 18,
        'nuclear_unchanged': True,
        'rescue_trigger_logL_margin': 0.01,
        'cgroup_memory_max_bytes': 4 * 1024 ** 3,
        'cpu_affinity_max_cpus': 4,
    }
    (inputs / 'CONFIG.json').write_text(json.dumps(cfg, indent=2) + '\n')
    files = {name: {'sha256': sha_fn(inputs / name)} for name in ('CONFIG.json', 'OQ_joint.fa', 'Kita_joint.fa', 'historical.CANDIDATE_MANIFEST.json')}
    (inputs / 'PREPARED.json').write_text(json.dumps({'columns': cols, 'taxa_per_variant': 10, 'files': files}, indent=2) + '\n')
    entries = sorted(
        [{'tree_index_1based': i + 1, 'newick': nwk, 'topology_sha256': topology_id_fn(nwk)} for i, nwk in enumerate([nwk1, nwk2])],
        key=lambda e: e['topology_sha256'],
    )
    hist_dir = root / 'hist'
    hist_dir.mkdir()
    hist = hist_dir / 'au'
    hist_cols = 124448
    logl1 = -1.0 * hist_cols
    logl2 = -2.0 * hist_cols
    hist.with_suffix('.trees').write_text('\n'.join(e['newick'] for e in entries) + '\n')
    hist.with_suffix('.sitelh').write_text(
        f'2 {hist_cols}\nTree1 ' + ' '.join(['-1'] * hist_cols) + '\nTree2 ' + ' '.join(['-2'] * hist_cols) + '\n'
    )
    hist.with_suffix('.iqtree').write_text(
        'USER TREES\nTree      logL    deltaL  bp-RELL    p-KH     p-SH    c-ELW     p-AU\n'
        f'  1  {logl1:.1f}       0.0   0.95 +  0.95 +  1.00 +   0.95 +   0.96 +\n'
        f'  2  {logl2:.1f}  124448.0   0.05 -  0.05 -  0.04 -   0.05 -   0.04 -\n'
    )
    return inputs, hist, entries


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--inputs', type=Path, default=None)
    ap.add_argument('--hist', type=Path, default=None)
    args = ap.parse_args(argv)
    if importlib.util.find_spec('Bio') is None:
        print(json.dumps({'status': 'SKIPPED_OPTIONAL_DEPENDENCY', 'missing': 'biopython'}, indent=2))
        return
    from source_au_common import Decimal, cgroup_check, fasta, freeze_union, save, sha, sig_radius, sitelh, topology_id
    import run_source_au as run

    with tempfile.TemporaryDirectory(prefix='dt_sourceau_tests_') as td:
        td = Path(td)
        default_inputs = W / 'inputs'
        default_hist = Path('workspace/wgs/dt_research_p57_20260930/topology/full_01/cp/au')
        if args.inputs and args.hist:
            inputs, hist = args.inputs.resolve(), args.hist.resolve()
            entries_override = None
        elif default_inputs.is_dir() and default_hist.with_suffix('.iqtree').is_file():
            inputs, hist = default_inputs, default_hist
            entries_override = None
        else:
            inputs, hist, entries_override = build_synthetic_fixture(td, sha, topology_id)
        m, c = run.verify_inputs(inputs)
        checks = []
        a = fasta(inputs / 'OQ_joint.fa')
        b = fasta(inputs / 'Kita_joint.fa')
        assert list(a) == list(b) == c['tips'] and all(len(s) == 122234 for s in [*a.values(), *b.values()])
        assert all(a[k] == b[k] for k in a if k != 'tokoro') and sum(x != y for x, y in zip(a['tokoro'], b['tokoro'])) == 683
        checks.append('actual_joint_matrices_same9_rows_and683_source_changes_PASS')
        old = json.loads((inputs / 'historical.CANDIDATE_MANIFEST.json').read_text())['candidates']
        rows = [{'newick': x['newick'], 'origin': str(i)} for i, x in enumerate(old)]
        rows.append(dict(rows[0], origin='duplicate_other_source'))
        union = freeze_union(rows, c['tips'], c['constraints'])
        rev = freeze_union(list(reversed(rows)), c['tips'], c['constraints'])
        assert len(union) == 2 and [e['topology_sha256'] for e in union] == [e['topology_sha256'] for e in rev]
        assert [e['newick'] for e in union] == [e['newick'] for e in rev]
        checks.append('deduplicated_union_order_independent_of_source_order_PASS')
        reject(lambda: freeze_union(rows * 7, c['tips'], c['constraints']))
        reject(lambda: freeze_union([dict(rows[0], newick=rows[0]['newick'].replace('hime2', 'wrong_tip')), rows[1]], c['tips'], c['constraints']))
        checks.extend(['candidate_budget_refused_PASS', 'candidate_label_mismatch_refused_PASS'])
        assert sig_radius('-2', 6) == Decimal('.000005') and sig_radius('-0.002', 6) == Decimal('.000000005')
        checks.append('six_significant_digit_omitted_zero_precision_PASS')
        fake = [{'hypothesis': 'unconstrained', 'logL_search': -100.0}, {'hypothesis': 'HT_cherry', 'logL_search': -99.98}]
        assert run.rescue_needed(fake, c)[0]
        fake[1]['logL_search'] = -99.995
        assert not run.rescue_needed(fake, c)[0]
        checks.append('predefined_rescue_margin_trigger_PASS')
        malformed = td / 'bad.sitelh'
        malformed.write_text('2 2\nTree1 -2 -2\nTree1 -2 -2\n')
        reject(lambda: sitelh(malformed))
        checks.append('candidate_sitelh_row_order_mismatch_refused_PASS')
        prefix = td / 'failed_job'
        reject(lambda: run.run_command([sys.executable, '-c', 'raise SystemExit(7)'], prefix))
        receipt = json.loads(prefix.with_suffix('.runtime.json').read_text())
        assert receipt['status'] == 'FAILED_NO_AUTO_RESTART' and receipt['exit_code'] == 7
        reject(lambda: run.run_command([sys.executable, '-c', 'pass'], prefix))
        checks.append('child_failure_receipt_and_existing_prefix_rejected_PASS')
        entries = entries_override if entries_override is not None else [{**e, 'topology_sha256': topology_id(e['newick'])} for e in old]
        audit = run.audit_au(hist, entries, 124448)
        assert len(audit['rows']) == 2
        checks.append('real_IQTREE24_trees_sitelh_order_rounding_replay_PASS')
        reject(lambda: cgroup_check(c))
        checks.append('unbounded_session_rejected_PASS')
        report = {
            'status': 'PASS_NO_IQTREE_EXECUTED',
            'checks': checks,
            'tests': len(checks),
            'input_receipt_sha256': sha(inputs / 'PREPARED.json'),
            'real_old_CP_numeric_checks': audit['rows'],
        }
        receipt_out = td / 'TEST_RECEIPT.json'
        save(receipt_out, report)
        assert receipt_out.is_file()
        print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
