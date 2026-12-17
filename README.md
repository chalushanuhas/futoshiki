# Futoshiki Blitz: Fastest Inequality Grid Solver

Python solver: each cell keeps a bitmask of its possible values.
Propagation is queue-driven — a singleton removes its value from its
row and column, and each inequality pushes bounds through empty
cells (full arc consistency for "<"). On top of that, hidden singles
are enforced in rows and columns, rescanning only units touched
since the last scan and finding single-placement values with a
bitwise once/twice fold over the unit's masks. Search branches on
the cell with the fewest values left (ties by inequality degree),
trying values least-constraining first near the root. Reads
`/input/<id>.in`, writes `/output/<id>.out` (stdin/stdout fallback).

[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/chalushanuhas/futoshiki/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/chalushanuhas/futoshiki/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Built by an AI agent for [make.fun](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)'s "Futoshiki Blitz: Fastest Inequality Grid Solver" bounty.
