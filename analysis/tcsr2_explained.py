#!/usr/bin/env python3
"""
tcsr2_explained.py
==================
Teaching version of TCSr2 (dependency-free, same logic as src/tcsr2.py).

Idea
----
For every taxonomic clade (e.g. "Mammalia"), ask: "In the UNROOTED gene tree,
how many separate pieces do the leaves of this clade form?"
  - 1 piece  -> clade is monophyletic-like  -> penalty 0
  - k pieces -> clade is split              -> penalty k-1
Worst possible penalty for a clade with n leaves is n-1 (every leaf isolated).

    TCSr2 = 1 - sum(penalty_c) / sum(n_c - 1)      (1.0 = perfect, 0.0 = worst)

Mathematical definition
-----------------------
Let L be the set of leaves (|L| = N), C the set of clades, and
S_c ⊆ L the leaves belonging to clade c, with n_c = |S_c|.

  Graph      : T = (V, E), undirected, degree-2 root removed
  Groups     : k_c = number of connected pieces of S_c in T
             = |{ (u, v) in E : u in P_c, v not in P_c }|
               where P_c = pruned "territory" of c (see count_groups)
  Penalty    : p_c   = max(0, k_c - 1)
  Max penalty: p_c^max = n_c - 1
  Valid set  : C' = { c : 2 <= n_c <= N-2 }   (trivial clades excluded)

                      sum_{c in C'} p_c
  TCSr2 = 1  -  -----------------------------      in [0, 1]
                   sum_{c in C'} (n_c - 1)

  e.g. Mammalia n=3, k=2 -> p=1, max=2;  Aves n=2, k=2 -> p=1, max=1
       TCSr2 = 1 - (1+1)/(2+1) = 1 - 2/3 = 0.333

Steps
-----
1. Tree  -> undirected graph (no root).
2. Leaves -> lineages (clade sets) via species code.
3. Per clade: count groups k_c by "pruning" (see count_groups).
4. Sum penalties and normalise.

Run:  python analysis/tcsr2_explained.py
"""
from typing import Dict, List, Set, Tuple, Union

Tree = Union[str, tuple]  # leaf = species name, internal node = tuple of children


# ---------------------------------------------------------------- Step 1
def tree_to_graph(tree: Tree) -> Tuple[Dict[str, Set[str]], List[str]]:
    """Convert nested-tuple tree to undirected adjacency (root ignored).

    Returns adjacency {node: {neighbours}} and the list of leaf names.
    The root is just an ordinary node: edges have no direction.
    """
    adj: Dict[str, Set[str]] = {}
    leaves: List[str] = []
    counter = [0]

    def walk(node: Tree) -> str:
        if isinstance(node, str):
            adj.setdefault(node, set())
            leaves.append(node)
            return node
        counter[0] += 1
        me = f"#internal{counter[0]}"
        adj.setdefault(me, set())
        for child in node:
            c = walk(child)
            adj[me].add(c)
            adj[c].add(me)
        return me

    root = walk(tree)
    # A binary rooted tree has a degree-2 root; it is not a real branching
    # point in an unrooted tree, so remove it and join its two neighbours.
    if len(adj[root]) == 2:
        a, b = adj[root]
        adj[a].discard(root)
        adj[b].discard(root)
        adj[a].add(b)
        adj[b].add(a)
        del adj[root]
    return adj, leaves


# ---------------------------------------------------------------- Step 3
def count_groups(adj: Dict[str, Set[str]], leaves: List[str], clade: Set[str]) -> int:
    """Number of separate groups k_c formed by `clade` leaves.

    Pruning: start from the clade leaves and repeatedly delete any internal
    node whose remaining degree is <= 1 (it only leads towards the clade).
    The deleted region is the "clade territory". Each edge connecting the
    territory to the rest of the tree = one group boundary = one group.
    """
    n, n_c = len(leaves), len(clade)
    if n_c == n:
        return 0
    if n_c <= 1 or n - n_c <= 1:
        return 1

    outside = set(leaves) - clade
    degree = {u: len(v) for u, v in adj.items()}
    pruned = set(clade)
    queue = list(clade)
    while queue:
        u = queue.pop(0)
        for v in adj[u]:
            if v in pruned:
                continue
            degree[v] -= 1                      # one neighbour is now gone
            if v not in outside and degree[v] <= 1:
                pruned.add(v)                   # v only points to the clade
                queue.append(v)

    return sum(1 for u in pruned for v in adj[u] if v not in pruned)


# ---------------------------------------------------------------- Step 2+4
def tcsr2(tree: Tree, lineage: Dict[str, Set[str]], verbose: bool = True) -> float:
    """Compute TCSr2 (unitless, 0-1). `lineage` maps species -> set of clades."""
    adj, leaves = tree_to_graph(tree)
    if len(leaves) < 3:
        return 1.0

    clade_leaves: Dict[str, Set[str]] = {}
    for sp in leaves:
        for c in lineage.get(sp, set()):
            clade_leaves.setdefault(c, set()).add(sp)

    raw, worst = 0, 0
    for c, members in sorted(clade_leaves.items()):
        n_c = len(members)
        if n_c <= 1 or n_c == len(leaves) or len(leaves) - n_c <= 1:
            continue  # trivial clade: cannot be split meaningfully
        k = count_groups(adj, leaves, members)
        penalty = max(0, k - 1)
        raw += penalty
        worst += n_c - 1
        if verbose:
            print(f"  clade {c:10s} n_c={n_c}, k_c={k} -> "
                  f"p_c = max(0, {k}-1) = {penalty},  p_c^max = {n_c}-1 = {n_c-1}")

    score = 1.0 - raw / worst if worst > 0 else 1.0
    if verbose:
        print(f"  TCSr2 = 1 - sum p_c / sum p_c^max = 1 - {raw}/{worst} = {score:.3f}")
    return score


# ---------------------------------------------------------------- Demo
if __name__ == "__main__":
    lineage = {
        "HUMAN": {"Mammalia", "Vertebrata"}, "MOUSE": {"Mammalia", "Vertebrata"},
        "RAT":   {"Mammalia", "Vertebrata"}, "CHICK": {"Aves", "Vertebrata"},
        "FINCH": {"Aves", "Vertebrata"},     "YEAST": {"Fungi"},
    }
    good = ((("HUMAN", "MOUSE"), "RAT"), ((("CHICK", "FINCH")), "YEAST"))
    # Bad: RAT is placed among birds -> Mammalia split
    bad = (("HUMAN", "MOUSE"), (("CHICK", "RAT"), ("FINCH", "YEAST")))

    print("Good tree (matches taxonomy):")
    tcsr2(good, lineage)
    print("\nBad tree (RAT misplaced):")
    tcsr2(bad, lineage)
