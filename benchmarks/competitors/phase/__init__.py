"""Equal-work, phase-timestamped fort.14 benchmark (MODE=phase).

Modules: ``synth`` (deterministic fixtures + expected hashes), ``canonical``
(numpy canonical form and hashes), ``runner`` (fresh-process blocks, noise
control), ``fit`` (t = a + b*N), ``stage0`` (adcircpy first-open probe).
adcircpy is GPL: it is imported only inside ``adapters/adcircpy_read.py``
subprocesses, never here.
"""
