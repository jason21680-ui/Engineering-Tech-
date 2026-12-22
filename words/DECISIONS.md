# Scope and failures
- Convention: clockwise labelled tours; linear lists with both endpoints free. Tags govern paragraphs. Bibliography numbers refer to Current.tex.
- Reference: use the prior check_3712.py anchored recursion; no second pasted implementation assumed. Use Python 3.12.16, no -O. Run python verify.py and compare stdout with expected.txt. Compile Current.tex using pdflatex with AMS and geometry.
- [VERIFIED] First minimum search stopped on an empty support at 111; explicitly check the support set before skipping only zero there. Through 22 the counts are 1817 attainable signed cases, of which 1438 are R1.
- [PROVED] Counting only cancelling pairs without checking connectivity would accept disconnected tables; require a last-exit tree. Dropping equalities from a linear word misses closure; instead cut a marked arc.
- [VERIFIED] Local TeX build: default format missing; fallback Tectonic did not supply a timely build; local format initialization and full AMS map produced six pages.
- [VERIFIED] Search record (indexed results only): OEIS-restricted queries included 9560105533440000 and 66920738734080000; 14520,101640,152460; 1980,13860,20790; 27379352,18876858; 14520,203280,1045440. No positive identification in returned hits. Direct database completeness unresolved. These probes cover labelled, indexed, anchored and marginal conventions. Search paths: multiset adjacencies/Simon Newcomb, cyclic descents, Carlitz, cyclic necklaces, BEST, MacMahon, clusters, transition totals and closed walks. No exhaustive historical scan of MacMahon or direct OEIS dump.
# Referee objections and dispositions
1. Priority? Remove priority claim; direct corollary risk remains.
2. Necklace stabilizers? Label before dividing (§1).
3. Missing current? Check support independently (§2).
4. Parity insufficient? Construct balanced connected table (§2).
5. Euler overcount? Specify last exits and root factor (§3).
6. Odd deficit ignores a loop colour? Sum all three unit vectors (§3).
7. Hidden coefficient errors? Exact polynomial dictionary comparison, not evaluations (§6).
8. Path ambiguity? Free endpoints; no simple piecewise path classification claimed (§4).
9. Simulation proves normality? No; separate permutation coupling (§5).
10. Scope creep? Many-colour result analytic only; no general multi-current formula or application benchmark.
