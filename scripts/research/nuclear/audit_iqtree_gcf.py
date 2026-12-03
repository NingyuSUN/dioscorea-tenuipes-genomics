"""Compare integer per-branch counts with IQ-TREE, allowing the two NNI alternatives to swap labels."""
import argparse, collections, csv, json, sys
from pathlib import Path
from Bio import Phylo

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
from gene_concordance import canonical


def extract_branch_ids(tree):
    U = frozenset(t.name for t in tree.get_terminals())
    root_children = set(tree.root.clades) if len(tree.root.clades) == 2 else set()
    by_split = collections.defaultdict(list)
    for c in tree.get_nonterminals():
        if c is tree.root:
            continue
        side = frozenset(t.name for t in c.get_terminals())
        if min(len(side), len(U - side)) < 2:
            continue
        raw = c.name if c.name is not None else c.confidence
        by_split[canonical(side, U)].append((c, raw))
    ids = {}
    for split, entries in by_split.items():
        if len(entries) > 1 and not all(c in root_children for c, _ in entries):
            raise ValueError(f'Duplicate non-root clades for split {sorted(split)}')
        labels = [str(int(float(raw))) for _, raw in entries if raw is not None and str(raw).strip() != '']
        if len(set(labels)) != 1:
            raise ValueError(f'Expected exactly one branch ID for split {sorted(split)}, got {labels}')
        bid = labels[0]
        if bid in ids:
            raise ValueError(f'Duplicate branch ID {bid}')
        ids[bid] = split
    return ids


def run_audit(independent, iqtree_prefix, out):
    ind = json.loads((Path(independent) / 'SUMMARY.json').read_text())
    by = {frozenset(json.loads(r['reference_split'])): r for r in ind['branches']}
    tree = Phylo.read(str(iqtree_prefix) + '.cf.branch', 'newick')
    ids = extract_branch_ids(tree)
    lines = [s for s in Path(str(iqtree_prefix) + '.cf.stat').read_text().splitlines() if not s.startswith('#')]
    rows = list(csv.DictReader(lines, delimiter='\t'))
    assert set(ids) == {r['ID'] for r in rows}
    assert set(ids.values()) == set(by)
    checks = []
    for r in rows:
        ours = by[ids[r['ID']]]
        n = ours['decisive_loci']
        fields = ['gCF_N', 'gDF1_N', 'gDF2_N', 'gDFP_N', 'gN']
        if n == 0:
            assert all(r[k] == 'NA' for k in fields), r
            checks.append({'branch': r['ID'], 'decisive_loci': 0, 'status': 'PASS_NA_DENOMINATOR'})
            continue
        assert int(r['gN']) == n
        assert int(r['gCF_N']) == ours['concordant']
        assert int(r['gDFP_N']) == ours['other_or_unresolved']
        assert sorted([int(r['gDF1_N']), int(r['gDF2_N'])]) == sorted([ours['alternative_1'], ours['alternative_2']])
        assert abs(float(r['gCF']) - ours['gCF_percent']) <= 0.00501
        checks.append({'branch': r['ID'], 'reference_split': json.loads(ours['reference_split']), 'decisive_loci': n, 'status': 'PASS_INTEGER_COUNTS_AND_ROUNDED_PERCENT'})
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    payload = {'status': 'PASS_INDEPENDENT_IQTREE_CROSSCHECK', 'loci': ind['loci'], 'branches_checked': len(checks), 'checks': checks, 'limits': 'Two implementations agree on estimated gene trees; biological and gene-tree-error interpretations remain separate.'}
    out.write_text(json.dumps(payload, indent=2) + '\n')
    return payload


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('--independent', type=Path, required=True)
    p.add_argument('--iqtree-prefix', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args(argv)
    run_audit(a.independent, a.iqtree_prefix, a.out)
    print(a.out.read_text())


if __name__ == '__main__':
    main()
