# Jython 2.7: dump VS120 .vsi metadata with Bio-Formats (no pixels read).
import sys, os
from loci.formats import ImageReader, MetadataTools
from loci.common import DebugTools
DebugTools.setRootLevel("ERROR")

root = sys.argv[1]
outdir = sys.argv[2]
if not os.path.isdir(outdir):
    os.makedirs(outdir)

def q(x):
    try:
        return None if x is None else x.value()
    except:
        return x

for dp, dn, fn in os.walk(root):
    for f in fn:
        if not f.lower().endswith('.vsi'):
            continue
        p = os.path.join(dp, f)
        if os.path.getsize(p) == 0:
            continue
        tag = p[len(root):].strip('\\').replace('\\', '__').replace(' ', '_')
        out = open(os.path.join(outdir, tag + '.txt'), 'w')
        r = ImageReader()
        meta = MetadataTools.createOMEXMLMetadata()
        r.setMetadataStore(meta)
        r.setOriginalMetadataPopulated(True)
        try:
            r.setId(p)
        except:
            out.write('ERROR %s\n' % e)
            out.close()
            continue
        out.write('FILE %s\nseries %d\n' % (p, r.getSeriesCount()))
        for s in range(r.getSeriesCount()):
            r.setSeries(s)
            out.write('\n== series %d name=%s X=%d Y=%d Z=%d C=%d T=%d res=%d type=%d\n' % (
                s, meta.getImageName(s), r.getSizeX(), r.getSizeY(), r.getSizeZ(), r.getSizeC(), r.getSizeT(),
                r.getResolutionCount(), r.getPixelType()))
            out.write('  px=%s %s  pz=%s  acq=%s\n' % (q(meta.getPixelsPhysicalSizeX(s)), q(meta.getPixelsPhysicalSizeY(s)),
                q(meta.getPixelsPhysicalSizeZ(s)), meta.getImageAcquisitionDate(s)))
            for c in range(r.getSizeC()):
                try:
                    out.write('  ch%d name=%s ex=%s em=%s\n' % (c, meta.getChannelName(s, c),
                        q(meta.getChannelExcitationWavelength(s, c)), q(meta.getChannelEmissionWavelength(s, c))))
                except:
                    out.write('  ch%d ?\n' % c)
            try:
                for pi in range(meta.getPlaneCount(s)):
                    if pi < 6:
                        out.write('  plane%d z=%s c=%s exp=%s posZ=%s\n' % (pi, meta.getPlaneTheZ(s, pi), meta.getPlaneTheC(s, pi),
                            q(meta.getPlaneExposureTime(s, pi)), q(meta.getPlanePositionZ(s, pi))))
            except:
                pass
            sm = r.getSeriesMetadata()
            for k in sorted(sm.keySet()):
                out.write('  S| %s = %s\n' % (k, sm.get(k)))
        gm = r.getGlobalMetadata()
        out.write('\n== global\n')
        for k in sorted(gm.keySet()):
            out.write('  G| %s = %s\n' % (k, gm.get(k)))
        r.close()
        out.close()
        print('done ' + tag)
