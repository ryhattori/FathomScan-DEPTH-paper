// Runs the CIDRE ImageJ plugin's own model fit (Cidre_Plugin.loadImages + cidreModel, defaults) without its window.
//   java -cp <ij.jar>;Cidre_Plugin.jar;. CidreRun <source folder> <file mask> <destination folder>
import java.io.File;
import java.lang.reflect.Method;

public class CidreRun {
    public static void main(String[] a) throws Exception {
        Cidre_Plugin p = new Cidre_Plugin();
        CidreOptions o = new CidreOptions();
        o.folderSource = a[0] + File.separator;
        o.fileFilterSource = a[1];
        o.folderDestination = a[2] + File.separator;
        new File(a[2]).mkdirs();
        Method load = Cidre_Plugin.class.getDeclaredMethod("loadImages", String.class, String.class, CidreOptions.class);
        load.setAccessible(true);
        long t = System.currentTimeMillis();
        if (!(Boolean) load.invoke(p, o.folderSource, o.fileFilterSource, o)) { System.out.println("LOAD FAILED"); System.exit(2); }
        Method fit = Cidre_Plugin.class.getDeclaredMethod("cidreModel", CidreOptions.class);
        fit.setAccessible(true);
        Object m = fit.invoke(p, o);
        System.out.println("CIDRERUN images=" + o.numImagesProvided + " lambdaVreg=" + o.lambdaVreg + " lambdaZero=" + o.lambdaZero
                + " working=" + o.workingSize.width + "x" + o.workingSize.height + " seconds=" + (System.currentTimeMillis() - t) / 1000.0
                + " model=" + (m != null));
        System.exit(m != null ? 0 : 3);
    }
}
