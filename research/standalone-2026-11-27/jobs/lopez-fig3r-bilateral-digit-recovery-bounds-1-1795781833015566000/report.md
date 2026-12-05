# What Figure 3R identifies about bilateral digit formation

Among hypophysectomized (HPS) axolotls represented by at least one scored day-42 forelimb, define success as at least one digit outline on **each** forelimb. With complete bilateral scoring, the empirical risk difference for GH+PRL1 minus saline is sharply bounded by **+26.7 to +77.8 percentage points**. At most two singleton limb records still leave at least **+10 points**. Four can produce equality or a small reversal, under the specific configurations below. This is an identification interval for the represented animals under each scoring scenario. Sampling uncertainty and population-level causal rescue are outside that interval's remit.

## Source reconciliation

Lopez et al., bioRxiv v1, posted 2 November 2026, DOI 10.64898/2026.10.31.762810. The preserved PDF is PMC13780584.1. On PDF page 25, read the cumulative boundaries of the colored stacks in Figure 3R from the zero baseline against the 0, 5, …, 25 vertical scale. Repeat on the publisher JPEG. Both images give the same cumulative heights. Adjacent differences recover the five category counts. The caption is on the next page and gives arm totals and the test label. The archived publisher JATS caption agrees with the PDF. The two renderings corroborate one published graphic. [Versioned PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC13780584.1/PMC13780584.1.pdf), [publisher Figure 3](https://www.biorxiv.org/content/biorxiv/early/2026/11/02/2026.10.31.762810/F3.large.jpg), [publisher JATS](https://www.biorxiv.org/content/early/2026/11/02/2026.10.31.762810.source.xml).

| Arm | Cumulative heights | Plotted counts, 0 through 4 outlines | Plotted total | Caption total |
|---|---|---|---:|---:|
| Sham saline | 5, 11, 14, 15, 16 | 5, 6, 3, 1, 1 | 16 | 16 |
| Sham GH+PRL1 | 3, 8, 13, 16, 17 | 3, 5, 5, 3, 1 | 17 | 18 |
| HPS saline | 6, 7, 10, 10, 10 | 6, 1, 3, 0, 0 | 10 | 10 |
| HPS GH+PRL1 | 3, 7, 12, 17, 18 | 3, 4, 5, 5, 1 | 18 | 18 |

The sham hormone discrepancy remains unresolved. The HPS per-limb point estimates are **4/10 versus 15/18** for any outline and **0.70 versus 1.83** mean outlines, saline versus GH+PRL1. These are 43⅓ percentage points and 1.13 outlines apart, respectively. They describe the observed limbs. Animal linkage is necessary to observe bilateral success directly.

The paper assigns Fisher–Freeman–Halton **p = 0.0418** to the within-HPS contrast in the text and caption. The fixed-margin probability-ordered two-sided calculation, including ties, gives **p = 0.092683** for the plotted **2×5** table, whose nominal null is the same category distribution in the two HPS arms. The **4×5** test gives **p = 0.440977** with the 17 plotted sham hormone limbs and asks whether the category distribution is the same across all four arms. Neither calculation establishes why the reported p-value differs. Both calculations use nominal limb-level tables and do not adjust for within-animal dependence. Nonsignificance is compatible with a range of biological effects, including rescue.

## Sharp animal-level bounds

Both forelimbs received the animal's assignment. Within each arm with L plotted limbs and s singleton records, there are (L−s)/2 two-record animals and s one-record animals, so the denominator is (L+s)/2 represented animals. Even L forces even s. Each singleton has one unobserved mate, which can score positive or zero. The model assumes each plotted record is a distinct forelimb with a valid binary score. No animal contributes to both arms and each contributes at most two forelimbs. We allow both pairings and missing outcomes to vary adversarially. Wholly unobserved animals fall outside this denominator. The sources do not supply a day-42 linkage key, attrition or exclusion accounting, complete-scoring confirmation, or animal counts by clutch and arm.

Under complete scoring, each zero limb can spoil at most one animal's bilateral success. At the opposite extreme, each bilateral success consumes two positive limbs. For the treated arm, 15 positives and 3 zero limbs among 9 animals yield 6 or 7 successes. For saline, 4 positives and 6 zero limbs among 5 animals yield 0, 1 or 2. All six cross-arm combinations are feasible. With missing mates, the analysis enumerates the number of positive singleton limbs, mixes the remaining scored limbs into pairs of compatible parity, and assigns all possible counts of positive missing mates for positive singletons. A singleton with a scored zero cannot become a bilateral success, so its missing mate's status has no impact. Arbitrary assignments of the original positive digit categories to the positive slots preserve the published ordinal margins.

| Singleton limb records (treated, saline) | Represented animals (treated, saline) | Sharp risk difference |
|---|---|---|
| 0, 0 | 9, 5 | 4/15 to 7/9 |
| 2, 0 | 10, 5 | 1/10 to 4/5 |
| 0, 2 | 9, 6 | 1/6 to 7/9 |
| 4, 0 | 11, 5 | −2/55 to 9/11 |
| 2, 2 | 10, 6 | 0 to 4/5 |
| 0, 4 | 9, 7 | 2/21 to 7/9 |

Each listed endpoint is attainable. For a complete-scoring lower-bound witness, the treated arm has 6 positive pairs, 3 mixed pairs and 0 zero pairs. Saline has 2 positive pairs, 0 mixed pairs and 3 zero pairs. The upper-bound witness uses (7, 1, 1) and (0, 4, 1) in the same order. These are mathematical witnesses only.

Exactly four singleton records can erase positivity in two ways. At (2, 2), equality requires all four observed singletons to be positive, with both treated mates zero and both saline mates positive. An equality witness uses five treated positive pairs and three mixed pairs, alongside one saline positive pair and three zero pairs. At (4, 0), reversal requires all four treated singleton limbs to be positive with zero mates. A reversal witness uses four treated positive pairs and three mixed pairs, alongside two saline positive pairs and three zero pairs. At (0, 4), the lower bound remains positive. Thus a linkage audit that finds a zero-digit singleton would suffice to preserve the sign if there were exactly four singleton records. If the count is higher, the sharp interval must be recomputed for that scenario.

## Exploratory animal-level exact tests

These are two-sided, probability-ordered Fisher tests of the **bilateral binary endpoint**, conditional on complete bilateral scoring and each compatible table. Their range is **0.020979–0.580420**. Two of six tables fall below 0.05. The tables have no supplied probabilities, so this count does not estimate the chance of significance. The nominal reference calculation assumes animal labels are exchangeable across arms under the null. Methods report random allocation of clutch-mates to experimental groups, but clutch membership and allocation counts are unavailable, so a clutch-restricted reference distribution cannot be recovered. The animal Fisher calculations apply to a different endpoint from the reported ordinal limb test.

| Treated successes / 9 | Saline successes / 5 | Exploratory p |
|---:|---:|---:|
| 6 | 0 | 0.030969 |
| 6 | 1 | 0.265734 |
| 6 | 2 | 0.580420 |
| 7 | 0 | 0.020979 |
| 7 | 1 | 0.090909 |
| 7 | 2 | 0.265734 |

## Interpretation and attribution

This is a day-42 morphology endpoint. A common calendar day post amputation does not demonstrate matched biological regeneration stage. A stage-matched analysis would ask a different question and could condition on a treatment-responsive variable. The separate axolotl blastema scRNA-seq comparison samples day 7 and uses four selected pooled libraries per condition, each pooling two animals. Its replication unit is the library. Tilapia fin area divided by body weight is a separate endpoint and normalization, with no role in the Figure 3R digit counts.

The closest result is the preprint's own HPS limb contrast. The selection review anticipated the basic bilateral bounds and four-singleton threshold. This receipt independently reproduces those findings and identifies the necessary singleton compositions and mate outcomes at the tipping budget. The public C01–C10 reassessment and coordinator ledger yielded no accepted contribution on this endpoint. The paper lists transcriptomic deposits and says analysis code will be made available on publication. The cached PMC package inventory, publisher JATS, and targeted public repository search yielded no limb-to-animal key or test settings. The publisher supplementary-material routes returned errors in the source-recovery context. Searches of specialist community archives surfaced neighboring regeneration and endocrine discussions, with no calculation for this endpoint in the material inspected. [Fight Aging!](https://www.fightaging.org/?p=63593), [Caudata forum](https://www.caudata.org/threads/axolotl-sex-change.28065/).

Run `python3 verify.py` from the job directory. Standard-library code independently recomputes the support by assembling whole-animal observation patterns, checks all 60 scenarios and the endpoint witnesses, reconstructs the four-singleton tipping patterns, and checks the exploratory animal probabilities and within-HPS limb probability. Run `python3 analysis.py` to regenerate the full result including the global limb test. Source hash checks establish snapshot identity. Category transcription was visual and can be checked against the archived figure and PDF page. The PDF/JATS credit the authors and carry CC BY-NC-ND 4.0 terms. The PNG is an unaltered page rendering for visual verification. Other snapshots retain their original attribution. 
