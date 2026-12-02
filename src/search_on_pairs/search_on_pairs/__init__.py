"""search_on_pairs: the search on pairs of Sections 3.5-3.6 of the paper.

Modules, in the order of the paper:
  model     fibres, selected pairs (standard monomials), cubic recount e(G), pairs crossing a hyperplane
  recentre  recentering a height function in its cone (Section 3.4)
  repair    a first auxiliary graph, made from G_h by SAT
  nearby    Algorithm 3.9, searching for a nearby auxiliary graph (steps N1-N3)
  blocks    the bipartite graph B(G', G_h) and its components (Lemma 3.10)
  gate      the exact realizability test: a height satisfying (3.2), or a dependence (3.5)
  blocksat  SAT proposals of changes in a few quadratic fibres (the further SAT search of Section 4.4)
  pairs     Algorithm 3.11, search on pairs (steps P1-P4)
  certify   the checks of Proposition 3.6
  realize   heights for a given graph from scratch
Dependencies: NumPy, SciPy, highspy, python-sat.
"""
__version__ = "2.0.0"
