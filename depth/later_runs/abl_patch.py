"""item 22: the two ablation switches, added to the released recipe's code (repo commit 206b628).

Run once on the extracted archive:  python abl_patch.py <code dir>
"""
import io
import sys
from pathlib import Path

root = Path(sys.argv[1])


def patch(rel, pairs):
    p = root / rel
    s = io.open(p, encoding="utf-8", newline="").read()
    CR = chr(13) + chr(10)
    crlf = CR in s
    s = s.replace(CR, chr(10))
    for old, new in pairs:
        assert s.count(old) == 1, (rel, old[:60], s.count(old))
        s = s.replace(old, new)
    io.open(p, "w", encoding="utf-8", newline="").write(s.replace(chr(10), CR) if crlf else s)


# ---------------------------------------------------------------- model: the single-plane head
patch("secreg/model.py", [(
    "def laplace_loss(pred, ccf_t, valid, tissue_t):",
    '''class OnePlaneNet(CoordNet):
    """Ablation (abl_oneplane): the same encoder and decoder, but the coordinates are not predicted per
    cell. One placement per image is regressed from the pooled top features: the CCF point of the canvas centre and
    the two in-plane vectors across the canvas (an anchoring: 9 numbers), plus one error scale b for the image. The
    coordinate of a cell is then o + u s + v t, with (s, t) the cell centre in canvas units (-0.5 .. 0.5). The
    tissue logit stays dense (the decoder's), so masks and scoring are as for the released network."""

    def __init__(self, *a, **kw):
        super().__init__(*a, **kw)
        c = self.ctx.in_features
        self.plane = nn.Sequential(nn.Linear(c, 256), nn.GELU(), nn.Linear(256, 10))
        nn.init.zeros_(self.plane[-1].weight)
        nn.init.zeros_(self.plane[-1].bias)

    def forward(self, x):
        feats = self.enc(x)
        feats = [feats[i] for i in self.idx]
        pooled = feats[-1].mean((2, 3))
        top = self.lat[-1](feats[-1]) + self.ctx(pooled)[..., None, None]
        y = self.smooth[-1](top)
        for i in range(len(feats) - 2, -1, -1):
            y = F.interpolate(y, size=feats[i].shape[-2:], mode="bilinear", align_corners=False)
            y = self.smooth[i](y + self.lat[i](feats[i]))
        out = self.head(y)
        q = self.plane(pooled).float()                                       # (B, 10)
        h, w = out.shape[-2:]
        t = (torch.arange(h, device=x.device, dtype=torch.float32) + 0.5) / h - 0.5
        s = (torch.arange(w, device=x.device, dtype=torch.float32) + 0.5) / w - 0.5
        o = q[:, 0:3, None, None]
        u = q[:, 3:6, None, None]
        v = q[:, 6:9, None, None]
        ccf = self.offset + CCF_SCALE * (o + u * s.view(1, 1, 1, w) + v * t.view(1, 1, h, 1))
        return {"ccf": ccf,
                "log_b": (q[:, 9] + 4.0)[:, None, None].expand(-1, h, w),
                "tissue": out[:, 4].float()}


def laplace_loss(pred, ccf_t, valid, tissue_t):''')])

# ---------------------------------------------------------------- trainer: the two switches
patch("tools/train_stage_a.py", [
    ("from secreg.model import CoordNet, laplace_loss  # noqa: E402",
     "from secreg.model import CoordNet, OnePlaneNet, laplace_loss  # noqa: E402"),
    ('''    a = ap.parse_args()
    torch.manual_seed(a.seed)''',
     '''    ap.add_argument("--abl-one-plane", action="store_true",
                    help="ablation: one placement per image regressed by a head (secreg.model.OnePlaneNet)")
    ap.add_argument("--abl-no-damage", action="store_true",
                    help="ablation: --real-aug without its damage (no split, turned or mirrored pieces, dropped "
                         "pieces, holes, tears or edge loss); rotation, warp, debris and lab artefacts stay")
    ap.add_argument("--synth-val", default=None,
                    help="synthetic validation shards from this folder instead of the last --synth folder")
    a = ap.parse_args()
    torch.manual_seed(a.seed)'''),
    ('''    synth_val = Pool(sorted(Path(a.synth[-1]).glob("val_*.npz")))          # the newest generator's val set''',
     '''    synth_val = Pool(sorted(Path(a.synth_val or a.synth[-1]).glob("val_*.npz")))   # the newest generator's val set'''),
    ('''    model = CoordNet(a.backbone, pretrained=a.init is None, weights=None if a.init else a.backbone_weights)''',
     '''    Net = OnePlaneNet if a.abl_one_plane else CoordNet
    model = Net(a.backbone, pretrained=a.init is None, weights=None if a.init else a.backbone_weights)'''),
    ('''        extra["lab_kinds"] = tuple(a.real_aug_lab_kinds)''',
     '''        extra["lab_kinds"] = tuple(a.real_aug_lab_kinds)
        if a.abl_no_damage:
            extra.update(p_split=0.0, p_holes=0.0, p_tears=0.0, p_edge_loss=0.0)'''),
    ('''            ck = {"model": model.state_dict(), "backbone": a.backbone, "step": step, "eval": ev}''',
     '''            ck = {"model": model.state_dict(), "backbone": a.backbone, "step": step, "eval": ev,
                  "arch": "oneplane" if a.abl_one_plane else "dense"}'''),
])

# ---------------------------------------------------------------- generator: intact synthetic sections
patch("secreg/synth.py", [(
    '''            grow = int(rng.choice([0, 1, 2, 3, 5, 8], p=[0.25, 0.2, 0.2, 0.15, 0.12, 0.08]))''',
    '''            grow = int(rng.choice([0, 1, 2, 3, 5, 8], p=[0.25, 0.2, 0.2, 0.15, 0.12, 0.08]))
            if c.extras.get("no_damage"):       # ablation: ventricles open, but no tissue lost round them
                grow = 0''')])
patch("tools/make_synth_cache.py", [
    ('''    a = ap.parse_args()''',
     '''    ap.add_argument("--no-damage", action="store_true",
                    help="ablation: intact sections only - no split into pieces (so no piece moved, turned, mirrored "
                         "or dropped), no fragment cut, holes, tears, edge loss or tissue lost round the ventricles")
    a = ap.parse_args()'''),
    ('''    gen = S.SectionSynth(atlas, S.config(a.preset))''',
     '''    kw = {}
    if a.no_damage:
        kw = dict(p_split_lr=0.0, p_bulb_lr=0.0, p_split_bulb=0.0, p_drop_pieces=0.0, p_piece_mirror=0.0,
                  p_fragment=0.0, p_holes=0.0, p_tears=0.0, p_edge_loss=0.0, extras={"no_damage": True})
    gen = S.SectionSynth(atlas, S.config(a.preset, **kw))'''),
])
print("patched")
