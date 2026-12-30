"""Search crystal and drive settings with an external learner, scored by cf.

`kamotsu learn` proposes settings from a table of scores. Every proposal is then
calculated with cf.pair and cf.dynamics. A prediction is never used as a result.
See docs/learned.md. This is a subpackage because cf.refined_replay fingerprints
the source files directly inside src/cf.
"""
