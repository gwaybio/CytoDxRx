# The report

`cytodxrx discover` writes `report.html`, which a person reads before approving the plan.
It shows, in order:

- the run, the decision rules and a table of the entries;
- what the plates share at each well position, before and after the applied corrections;
- the checks after correcting;
- the limitations of the design that `inspect` found;
- for each artifact, its test, its notes, its fitted parameters and a drawing of the size of its correction at every position.

## Checks after correcting

**Tests on the corrected values.**
Every test runs again on the values left by all the applied corrections.
A correction fitted on the same wells removes what its own test measures, so a large p-value after an applied correction is expected and proves nothing.
The report points out the two results that do matter: a test that still finds its artifact after it was corrected, and one that finds an artifact only after the other corrections.

**Do the corrections keep biology?**
The report compares three kinds of pairs of compound wells, by the median correlation of their profiles before and after correcting:

| Pairs                                | Share                         | A good correction     |
| ------------------------------------ | ----------------------------- | --------------------- |
| replicates at other positions        | the compound                  | keeps them alike      |
| replicates at the same position      | the compound and the position | makes them less alike |
| other compounds at the same position | the position                  | brings them towards 0 |

Pairs are compared only within one kind of cells, and only on different plates for the same position.
Features are standardized over the wells in use and each plate is centered, as for the drawings.

Only replicates at other positions show whether biology is kept.
If no compound is at two positions, the design cannot show it: what replicates at the same position lose may be biology or their plates' position effect, and the report says so.
Keeping biology then rests on the assumption that compounds are placed independently of position.
So a design that places some replicates at other positions, as a second plate layout of the same compounds does, lets the report check its corrections.

The report notes when replicates at other positions become less alike (some biology may have been removed, or a position effect their positions shared), and when other compounds at the same position move further from 0 (an over-correction, or an added position effect).
These are checks for a person to read, not tests: they have no p-value and no threshold.
