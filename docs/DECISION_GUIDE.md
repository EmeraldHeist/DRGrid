# Decision guide

The report ends with a decision table. In short:

**Flags**
- **STOP**: the analysis cannot be interpreted as designed. Fix the input and rerun.
- **REVIEW**: look at it and write down what you decided and why. Common ones: an empty dose × plate cell; a solvent used by only some groups; controls in different wells from treated libraries; groups that share controls; a count scale that differs from a reference count.

**Results**
| Result | Carry forward as | Do not |
|---|---|---|
| Passes in every lane (and treated-only) | robust | read it as mechanism, harm or potency |
| Passes in some lanes | lane-dependent, with the range of counts | quote a single lane's count |
| Borderline after the full shuffles | undecided: rerun with more shuffles or fresh seeds | treat one short run as final |
| Hits with controls only | control-dependent (a step, not a dose response) | call it a dose response |
| Fails everywhere | not detected, with the minimum detectable slope | say "no effect" |
| Small global statistic p but no hits | possible weak, diffuse response | call it a responder without a rule fixed in advance |
| Similar steps in groups that share controls, but not similar gradients | the shared controls drive the similarity | compare groups using steps; use treated-only gradients |

**Always**
- Agreement between methods run on the same libraries is not independent confirmation.
- Never add a rule after seeing results without listing it as post hoc and showing results under both rules.
- A chemical with a robust response in one dataset has not been shown to act the same way elsewhere.
