# Depict.jar: background files read in a fixed (NTFS) order (scripts/p10_sorted_listing_jar.py)

run: 2026-12-04 11:04
- base: work\p10_sorted_listing\Depict_before_sorted.jar MD5 8897997b0bd4a5c50e76f8c0d004f9f1
- compiled: depict/DepictFiles$1.class, depict/DepictFiles.class
- main class: one call site changed, no other javap difference:
    4433: invokevirtual                 // Method java/io/File.listFiles:()[Ljava/io/File;
    4433: invokestatic                 // Method depict/DepictFiles.listFiles:(Ljava/io/File;)[Ljava/io/File;
- check: main class passes -Xverify:all; DepictFiles order = NTFS order on 6 test names
- output: depict/src/java/dist/Depict.jar MD5 63018ccf37b49113b7b92bbcb56eb089

