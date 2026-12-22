# Repetitions in three-colour circular words

Arrange three colours around a circle with fixed multiplicities. Count equal neighbours, including the closing edge. How few repeats are possible once the imbalance between forward and reverse transitions is fixed?

Read the [research draft](Current.pdf), inspect the [LaTeX source](Current.tex) or start with the [three-class example](Three_Class_Networks.pdf).

Run from this folder with Python 3.12 and assertions enabled.

```sh
python3 check_3712.py
python3 verify.py > actual.txt
diff -u expected.txt actual.txt
```

The full verifier reproduced [the reference output](expected.txt) locally. It checks 785 sorted positive triples through total size 30, including 40 at size 22. The final simulations use a fixed seed. Finite checks do not establish every statement in the draft.

[Claim ledger](LEDGER.md) · [Scope decisions](DECISIONS.md) · [Open review questions](ASSESSMENT.md)

Proof labels reflect the draft author's assessment. Priority and independent peer review remain open.
