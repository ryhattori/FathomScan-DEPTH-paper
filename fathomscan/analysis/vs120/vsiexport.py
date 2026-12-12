# Jython 2.7 + Bio-Formats: export chosen VS120 series to raw little/big-endian uint16, plane-major [c][z][y][x].
# usage: jython vsiexport.py jobs.txt outdir
# jobs.txt lines: tag|vsi path|series name|level(0 full,1 half,...)|channels (e.g. 0 or 0,1,2)
import sys, os, json
from java.io import FileOutputStream, BufferedOutputStream
from loci.formats import ImageReader, MetadataTools
from loci.common import DebugTools
DebugTools.setRootLevel("ERROR")

jobs, outdir = sys.argv[1], sys.argv[2]
if not os.path.isdir(outdir):
    os.makedirs(outdir)
for line in open(jobs):
    line = line.strip()
    if not line or line.startswith('#'):
        continue
    tag, path, sname, level, chans = line.split('|')
    level = int(level)
    chans = [int(c) for c in chans.split(',')]
    if os.path.exists(os.path.join(outdir, tag + '.json')):
        print('skip ' + tag)
        continue
    r = ImageReader()
    meta = MetadataTools.createOMEXMLMetadata()
    r.setMetadataStore(meta)
    r.setId(path)
    base = None
    for s in range(r.getSeriesCount()):
        if meta.getImageName(s) == sname:
            base = s
    if base is None:
        print('NOT FOUND ' + tag)
        r.close()
        continue
    s = base + level
    r.setSeries(base)
    X0 = r.getSizeX()
    px = float(meta.getPixelsPhysicalSizeX(base).value())
    r.setSeries(s)
    X, Y, Z = r.getSizeX(), r.getSizeY(), r.getSizeZ()
    info = {'tag': tag, 'path': path, 'series_name': sname, 'series_index': s, 'level': level,
            'X': X, 'Y': Y, 'Z': Z, 'C': chans, 'full_X': X0, 'um_per_px': px * float(X0) / X,
            'little_endian': bool(r.isLittleEndian()), 'bpp': 2, 'order': 'c,z,y,x'}
    pz = []
    for z in range(Z):
        try:
            pz.append(float(meta.getPlanePositionZ(base, r.getIndex(z, 0, 0)).value()))
        except:
            pz.append(None)
    info['z_um'] = pz
    fos = BufferedOutputStream(FileOutputStream(os.path.join(outdir, tag + '.bin')), 1 << 24)
    strip = max(1, (64 << 20) // (X * 2))
    for c in chans:
        for z in range(Z):
            idx = r.getIndex(z, c, 0)
            y = 0
            while y < Y:
                h = min(strip, Y - y)
                fos.write(r.openBytes(idx, 0, y, X, h))
                y += h
        print('%s c%d done' % (tag, c))
    fos.close()
    r.close()
    f = open(os.path.join(outdir, tag + '.json'), 'w')
    f.write(json.dumps(info))
    f.close()
    print('done ' + tag)
