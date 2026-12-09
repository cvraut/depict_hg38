# Depict.jar patch: gene-prioritization limit 5,000 -> 20,000 genes (scripts/p4_patch_jar.py)

- original jar MD5 8cdd9509ad7c8a8001a6922cebccc096 (original/, untouched)
- patched working jar MD5 f9dc5346490c5b91e57c0782e0f37e8a (depict/src/java/dist/Depict.jar)
- class depict/PerformPathwayAnalysisSusceptibilityLoci.class: byte offset 20358 in the class file; javap difference (the only one):
  - before: `5487: sipush        5000`
  - after:  `5487: sipush        20000`
