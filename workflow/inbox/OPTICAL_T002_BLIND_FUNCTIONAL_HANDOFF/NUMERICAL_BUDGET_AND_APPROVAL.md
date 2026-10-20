# Budget gate — user approval required

T001 accepted cumulative scientific-command wall time:

`588.094870400133 / 600 seconds`

Remaining authorization:

`11.905129599867 seconds`

To finish optical T002, the proposed (NOT YET APPROVED) revised allocation is:

- cumulative ceiling: **700 seconds** (increase of 100 seconds from the original 600-second ceiling);
- OPTICAL_T002 consumption cap: **75 additional seconds**;
- maximum 25 seconds per command;
- two CPU threads, one worker process, at most one repair cycle;
- never reset historical consumed time or erase a failed command.

**Explicit approval text Wen can provide to local Codex:**

> I authorize increasing the cumulative scientific-command ceiling for this project from 600 to 700 seconds, with OPTICAL_T002 allowed to consume at most 75 additional seconds. Preserve the 588.094870400133 seconds already consumed, follow the fixed task gates and return without launching later stages.

Until that separate explicit approval exists, local Codex may review/edit/document and perform only genuinely affordable checks under the current remaining limit. It should not launch the large spectral tomography/training/final-test experiment. Return `BUDGET_STOP` if it cannot proceed safely.

**Do not interpret the act of forwarding this packet as approval to raise the ceiling.**
