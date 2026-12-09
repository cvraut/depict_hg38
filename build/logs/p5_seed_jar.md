# Depict.jar: optional fixed random seed (scripts/p5_seed_jar.py)

run: 2026-11-24 14:09
- base: Phase 4 jar MD5 3889e036e0a59fa6202ab98ba999fcb8 (git 6e98787, scripts/p4_patch_jar.py)
- check: unedited repo source of the permutation task compiles to the shipped class (javap identical)
- main class: 2 call sites Math.random() -> DepictRandom.random(); no other javap difference
- permutation task: recompiled with a per-task Random (+15 javap lines)
- output: depict/src/java/dist/Depict.jar MD5 e774dd1a09e85e454798ee91dfce8818
