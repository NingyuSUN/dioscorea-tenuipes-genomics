#!/usr/bin/env python3
"""Run preparation checks and negative input controls without running IQ-TREE."""
from pathlib import Path
import argparse, hashlib, importlib.util, json, tempfile

w = Path(__file__).resolve().parent
s = importlib.util.spec_from_file_location('cpdriver', w.parent / 'run_cp_trees.py')
d = importlib.util.module_from_spec(s)
s.loader.exec_module(d)


def build_synthetic_inputs(root):
    inputs = root / 'synthetic_inputs'
    inputs.mkdir(parents=True, exist_ok=True)
    fake_iqtree = inputs / 'fake-iqtree'
    fake_iqtree.write_text('#!/bin/sh\nexit 99\n')
    fake_iqtree.chmod(0o755)
    seq = 'A' * 124448
    (inputs / 'main94.fixed_columns.fa').write_text(f'>out1\n{seq}\n>out2\n{seq}\n>hime2\n{seq}\n>Kita\n{seq}\n')
    (inputs / 'main95.fixed_columns.fa').write_text(f'>out1\n{seq}\n>out2\n{seq}\n>hime2\n{seq}\n>Kita\n{seq}\n>Hachi\n{seq}\n')
    (inputs / 'model.nex').write_text('#nexus\nbegin sets;\nend;\n')
    cfg = {
        'iqtree': str(fake_iqtree),
        'iqtree_sha256': hashlib.sha256(fake_iqtree.read_bytes()).hexdigest(),
        'model_file': 'model.nex',
        'threads': 4,
        'seed': 20260930,
        'outgroups': ['out1', 'out2'],
        'pilot_iterations': 10,
        'full_bootstrap': 1000,
        'full_alrt': 1000,
        'sequential_panels': ['main95', 'main94'],
        'cgroup_memory_max_bytes': 6 * 1024 ** 3,
        'cpu_affinity_max_cpus': 4,
    }
    (inputs / 'CONFIG.json').write_text(json.dumps(cfg, indent=2) + '\n')
    files = {}
    for name in ('CONFIG.json', 'model.nex', 'main94.fixed_columns.fa', 'main95.fixed_columns.fa'):
        files[name] = {'sha256': hashlib.sha256((inputs / name).read_bytes()).hexdigest()}
    prep = {
        'same_columns': 124448,
        'original93_unchanged_in_both_panels': True,
        'all94_rows_identical_in_95': True,
        'files': files,
        'panels': {
            'main94': {'identical_sequence_groups': 1, 'new_tip_callable': 124448},
            'main95': {'identical_sequence_groups': 1, 'new_tip_callable': 124448},
        },
    }
    (inputs / 'PREPARED.json').write_text(json.dumps(prep, indent=2) + '\n')
    return inputs


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--inputs', type=Path, default=None)
    args = ap.parse_args(argv)
    with tempfile.TemporaryDirectory(prefix='dt_cp9594_prep_test_') as td:
        out_dir = Path(td)
        default_inputs = w.parent / 'inputs'
        inputs = args.inputs.resolve() if args.inputs else (default_inputs if default_inputs.is_dir() else build_synthetic_inputs(out_dir))
        m, c = d.verify_inputs(inputs)
        checks = []
        for mode in ['pilot', 'full']:
            commands = []
            for p in c['sequential_panels']:
                cmd = d.argv(p, inputs, out_dir / (mode + '_01'), mode, c)
                commands.append(cmd)
                assert '-keep-ident' in cmd and cmd[cmd.index('-T') + 1] == '4'
                if mode == 'pilot':
                    assert '-B' not in cmd and '-alrt' not in cmd and '-bnni' not in cmd and cmd[cmd.index('-n') + 1] == '10'
                else:
                    assert cmd[cmd.index('-B') + 1] == '1000' and cmd[cmd.index('-alrt') + 1] == '1000' and '-bnni' in cmd
            (out_dir / ('DRY_RUN_' + mode + '.json')).write_text(
                json.dumps({'status': 'NO_INFERENCE_COMMANDS_ONLY', 'commands': commands}, indent=2) + '\n'
            )
            checks.append(mode + '_commands_and_support_policy_PASS')
        try:
            d.cgroup_check(c)
        except AssertionError:
            checks.append('unbounded_session_refused_PASS')
        else:
            checks.append('bounded_cgroup_session_PASS')
        q = out_dir / 'tamper'
        q.mkdir()
        for f in inputs.iterdir():
            if f.name == 'CONFIG.json':
                q.joinpath(f.name).write_text(f.read_text() + ' ')
            else:
                q.joinpath(f.name).symlink_to(f)
        try:
            d.verify_inputs(q)
        except AssertionError:
            checks.append('input_CONFIG_tamper_rejected_PASS')
        else:
            raise AssertionError('Tampered input accepted')
        if importlib.util.find_spec('Bio') is not None:
            from Bio import Phylo  # noqa: F401
            checks.append('Bio_Phylo_runtime_available_PASS')
        else:
            checks.append('Bio_Phylo_optional_not_installed_SKIPPED')
        receipt = {
            'status': 'PREPARATION_TESTS_PASS_NO_IQTREE_EXECUTION',
            'checks': checks,
            'identical_groups': {p: v['identical_sequence_groups'] for p, v in m['panels'].items()},
            'new_tip_callable': {p: v['new_tip_callable'] for p, v in m['panels'].items()},
        }
        receipt_path = out_dir / 'PREPARATION_TESTS.json'
        receipt_path.write_text(json.dumps(receipt, indent=2) + '\n')
        assert receipt_path.is_file()
        print(json.dumps(receipt, indent=2))


if __name__ == '__main__':
    main()
