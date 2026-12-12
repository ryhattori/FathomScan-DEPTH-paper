CIDRE for analysis/cidre_flat.py (13 Nov 2026).
Source: the ImageJ plugin of github.com/smithk/cidre (trunk/imagej/src, GPL v2+), compiled from its Java source with one
line changed in Cidre_Plugin.getEntropy: `hist[(int)doubleArray[x][y]]++` ->
`hist[Math.max(0, Math.min(options.bitDepth - 1, (int)doubleArray[x][y]))]++`. The plugin reduces each image with a
bicubic kernel, which undershoots below zero on our tiles, and the unmodified line then stops with an
ArrayIndexOutOfBoundsException; the MATLAB original's hist() puts such values in the end bins, as the patched line does.
CidreRun.java calls the plugin's own loadImages() and cidreModel() with its defaults (no window).
Compiled classes: C:\FathomScan-tmp\cidre\patched (javac of Fiji's bundled JDK 21, ij-1.54p.jar on the classpath).
