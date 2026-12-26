"""Set the panel labels of Figures S1, S2, S4-S8, S10-S13 and S18-S26 on the plates of paper2_manuscript_v0.25.6/."""
from pathlib import Path
import hashlib
import json
import sys
import subprocess
import tempfile
import shutil

from PIL import Image
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
import audit_panel_alignment as alignment
from audit_panel_alignment import require_matplotlib_panel_alignment

mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
                     "svg.hashsalt": "si296",
                     "pdf.fonttype": 42, "svg.fonttype": "none", "font.size": 8,
                     "image.interpolation": "none", "figure.autolayout": False})
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
QA = HERE / "qa"
TOOLS = Path(alignment.__file__).resolve().parent
MS = ROOT.parent / "paper2_manuscript_v0.25.6"
WIDTH_MM = 178
INK = "#1f3142"

PLATES = {
    1: ("figures/figure_S1_boxes_six_runs_160ns.png",
        "5f10b378d930b912d62c4a625a8782b19ea3570d8944721c8d23a31fec76054e"),
    2: ("figures/figure_S18_kw_pair_layouts.png",
        "0a6efaff60aa08e7e5d8e039a1c795a232792cf14a4cfc6d7bb3dc38ae9284a1"),
    4: ("figures/figureS4_chain_scope.png",
        "3592e907e0a24c5777302dd5237cfd46dc600e4cff88bff39eb9bcd4e5d16fa7"),
    5: ("figures/figureS5_pure_spacing.png",
        "9ba1226337d17ab06ebd903145bd91c1e5923d20e8cf68e4e3cf11492fc331d4"),
    6: ("figures/figureS6_rules.png",
        "1aac766e6a7d50a3177120d9ece170a04bb62c87716320b13bebbb22aa12a06e"),
    7: ("figures/figureS7_denominators.png",
        "67cac6d0b40943be1bc27f8a7923fe7852980a60faa2460c2c05222ceb1a0338"),
    8: ("figures/interface.png",
        "b00355b7d16213ad2cc6f953cfc339dd6fd6fa5a76a1a876fa94278c5b4c5910"),
    10: ("figures/figureS10.png",
        "c90335deaa742145068a748cdf961b8aa0352a49eb836a951e424d69f42937b5"),
    11: ("figures/blocks254.png",
        "ea4fa24f4e57fa8726a9503f900f0dbcb596118728b0b3b4d6d600cd5077ef5b"),
    12: ("revision/fig4_256/figureS12.png",
        "9f4fdeaf6c1ec903f40dfa18de4d50e2fd1d0c7ec8a5ad431109a1e6fa687e71"),
    13: ("revision/fig5_256/figureS13.png",
        "30ea79c1ebddd85f1fe9ae67dc72a1d8334f424abf3d0ad64e0c2b41784282c5"),
    18: ("figures/transfer252.png",
        "9ce88da7f7813fb6a55a66d881ba3dcfb6c0545f35d389189a16a5aa999a2df9"),
    19: ("revision/fig26_256/figure2.png",
        "5db9ba952b4a0cbe7bb2befcca9f585f12c408f5aaa9fb4903369fd0b3dbd1ba"),
    20: ("figures/network.png",
        "6ec88c4551ab689360c99680718002a697b0ed8f430f93b0724a67418d858523"),
    21: ("revision/fig4_256/figure4.png",
        "13cc90090487b2a3e6037582c77b991a06cd81f6b261bd83bad4f0dba6a8539f"),
    22: ("revision/fig5_256/figure5.png",
        "d20397f2550a0f90c63d05b7c1e44b619b351d184a532884f6ec3bdbfb2ba9a8"),
    23: ("revision/fig26_256/figure6.png",
        "b109cae8dad3df1f14842f257161edf5a7782cd80ae17da1bd612b4260b45e6f"),
    24: ("revision/fig26_256/figure7.png",
        "22970ac866059225038f40514625d588dbd5c3ba26f4200df4b286b14cea6704"),
    25: ("figures/model_spacing.png",
        "ec179cb7b4afce6461de1e3be96aa2fb5d0eb2573df53cdb9e19e696301e37eb"),
    26: ("figures/model_checks.png",
        "3a14dd4c564ddf5329bf6555e0c22b31ae3bdfd8740797b6648719f8aa8e9511"),
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class Plate:
    def __init__(self, number, width, height):
        self.n = number
        self.name = f"S{number}"
        plate, self.sha = PLATES[number]
        self.source = MS / plate
        self.relative = f"figures/figureS{number}.png"
        self.target = ROOT / self.relative
        assert digest(self.source) == self.sha, self.source
        raw = Image.open(self.source)
        assert raw.getchannel("A").getextrema() == (255, 255)
        self.data = raw.convert("RGB")
        self.k = self.data.width / (780 if number <= 13 else 850)
        self.w, self.h = self.px(width), self.px(height)
        self.base = Image.new("RGB", (self.w, self.h), "white")
        self.records, self.labels, self.panels, self.rows, self.cols = [], [], {}, [], []

    def px(self, value):
        return round(value * self.k)

    @staticmethod
    def check_border(tile, bounds):
        arr = np.asarray(tile)
        if not (np.all(arr[[0, -1]] == 255) and np.all(arr[:, [0, -1]] == 255)):
            raise ValueError(("Nonwhite crop edge", bounds,
                              [int(x.min()) for x in (arr[0], arr[-1], arr[:, 0], arr[:, -1])]))

    def tile(self, bounds, dx=0, dy=0, omit=()):
        l, t, r, b = map(self.px, bounds)
        assert 0 <= l < r <= self.data.width and 0 <= t < b <= self.data.height, bounds
        src = self.data.crop((l, t, r, b))
        self.check_border(src, bounds)
        mask = Image.new("L", src.size, 255)
        removed = []
        for area in omit:
            u, v, x, y = map(self.px, area)
            assert l <= u < x <= r and t <= v < y <= b, area
            label = self.data.crop((u, v, x, y))
            self.check_border(label, area)
            assert np.asarray(label).min() < 200, area
            mask.paste(0, (u-l, v-t, x-l, y-t))
            removed.append([u, v, x, y])
        left, top = l + self.px(dx), t + self.px(dy)
        right, bottom = left + r-l, top + b-t
        assert 0 <= left < right <= self.w and 0 <= top < bottom <= self.h, bounds
        assert np.all(np.asarray(self.base.crop((left, top, right, bottom))) == 255), bounds
        self.base.paste(src, (left, top), mask)
        self.records.append(dict(source=[l,t,r,b], output=[left,top,right,bottom], text_only=removed))

    def key(self, x, y, value, size=13.5, bold=False, angle=0, color=INK, ha="center"):
        self.labels.append((x, y, value, size, bold, angle, color, ha))

    def letter(self, x, y, value):
        self.key(x, y, value, 17, True)

    def group(self, ids, x_ranges, y_ranges):
        assert len(ids) == len(x_ranges)*len(y_ranges)
        names = np.array(list(ids)).reshape(len(y_ranges), len(x_ranges))
        self.rows += [list(row) for row in names if len(row)>1]
        self.cols += [list(col) for col in names.T if len(col)>1]
        for i,(top,bottom) in enumerate(y_ranges):
            for j,(left,right) in enumerate(x_ranges):
                self.panels[str(names[i, j])] = [left, top, right, bottom]

    def verify(self, image):
        for record in self.records:
            l, t, r, b = record["source"]
            original = np.asarray(self.data.crop((l, t, r, b)))
            result = np.asarray(image.crop(record["output"]))
            ink = (original != 255).any(axis=-1)
            for u, v, x, y in record["text_only"]:
                ink[v-t:y-t, u-l:x-l] = False
            assert np.array_equal(result[ink], original[ink])
            record["unchanged_ink_pixels"] = int(ink.sum())

    def export(self):
        scale = self.w / (WIDTH_MM / 25.4)
        fig = plt.figure(figsize=((self.w+0.01)/scale,(self.h+0.01)/scale), dpi=scale)
        fig.patch.set_alpha(0)
        for name, (l,t,r,b) in self.panels.items():
            a = fig.add_axes([self.px(l)/self.w,1-self.px(b)/self.h,
                              (self.px(r)-self.px(l))/self.w,(self.px(b)-self.px(t))/self.h],
                             label=name, frameon=False)
            a.set_axis_off()
        for x,y,value,size,bold,angle,color,ha in self.labels:
            fig.text(self.px(x)/self.w,1-self.px(y)/self.h,value,
                     family="DejaVu Sans" if "₂" in value else "sans-serif",
                     fontsize=size*self.k*72/scale, fontweight="bold" if bold else "normal",
                     ha=ha, va="center", color=color, rotation=angle, rotation_mode="anchor")
        QA.mkdir(exist_ok=True)
        require_matplotlib_panel_alignment(
            fig, json_out=QA/f"{self.name}.alignment.json", strict=True,
            row_groups=self.rows, column_groups=self.cols, panel_ids=list(self.panels),
            tolerance_pt=1.5, gutter_tolerance_pt=1.5)
        overlay = Image.fromarray(np.asarray(fig.canvas.buffer_rgba()).copy())
        assert overlay.size == self.base.size
        overlaps = (np.asarray(overlay)[:,:,3]>0) & (np.asarray(self.base)!=255).any(-1)
        if overlaps.any():
            raise ValueError((self.name, "new text touches ink at", np.argwhere(overlaps)[0]/self.k))
        result = self.base.copy()
        result.paste(overlay, mask=overlay.getchannel("A"))
        self.check_border(result, "assembled image")
        bg = fig.add_axes([0,0,1,1], zorder=-10)
        bg.set_axis_off()
        bg.imshow(np.asarray(self.base), interpolation="none", aspect="auto")
        self.pdf_checks(fig)
        plt.close(fig)
        self.target.parent.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir=QA) as tmp:
            png = Path(tmp)/"plate.png"
            if self.n in (5,6):
                shutil.copyfile(self.source, png)
            else:
                result.save(png, dpi=(scale,scale))
            saved = Image.open(png).convert("RGB")
            assert np.array_equal(np.asarray(saved), np.asarray(result))
            self.verify(saved)
            shutil.copyfile(png,self.target)
            assert digest(png) == digest(self.target)
        provenance = dict(figure=self.name,path=self.relative, input_sha256=self.sha,
                          output_sha256=digest(self.target),width_mm=WIDTH_MM,
                          pixel_size=result.size, native_ppi_at_178_mm=round(scale,2),
                          tiles=self.records,keys=self.labels)
        (QA/f"{self.name}.tiles.json").write_text(json.dumps(provenance,indent=2,ensure_ascii=False)+"\n")
        print(self.name, result.size, "retained ink", sum(x["unchanged_ink_pixels"] for x in self.records),flush=True)

    def pdf_checks(self,fig):
        name=self.name
        fig.savefig(QA/f"{name}.svg", dpi="figure", metadata={"Date":None})
        fig.savefig(QA/f"{name}.pdf", dpi="figure", metadata={"CreationDate":None})
        def audit(script, *args):
            return subprocess.run([sys.executable,"-B",str(TOOLS/script),name+".pdf",*args],
                                  cwd=QA, text=True, capture_output=True)
        pdf = audit("audit_pdf_text.py","--min-pt","5","--json")
        (QA/f"{name}.text.json").write_text(pdf.stdout)
        if pdf.returncode and not (pdf.returncode == 2 and not self.labels):
            raise RuntimeError(pdf.stdout+pdf.stderr)
        report = audit("audit_figure_collisions.py","--json-out",name+".collision.json")
        if report.returncode and not (report.returncode == 2 and not self.labels):
            raise RuntimeError(report.stdout+report.stderr)

def build(n):
    if n == 1:
        p = Plate(n, 780, 407)
        p.tile((0,27,780,198),dy=11)
        p.tile((0,300,780,473),dy=-73)
        for x,condition in zip([128,390,652],["Unrestrained","Separated","Near"]):
            p.key(x,17,condition,14,True)
        for i,model in enumerate(("AA-C","AA-F")):
            p.key(17,122+i*190,model,14,True,90)
            for j in range(3):
                p.letter(45+j*262,48+i*190,"abcdef"[3*i+j])
        p.group("abcdef",[(40,216),(302,478),(564,740)],[(38,209),(227,400)])
    elif n == 2:
        p = Plate(n,780,404)
        p.tile((0,25,780,422),dy=-20)
        p.letter(42,17,"a")
        p.letter(432,17,"b")
        p.group("ab",[(66,315),(456,705)],[(47,395)])
    elif n == 4:
        p = Plate(n,780,417)
        p.tile((0,87,780,298),dy=-54)
        p.tile((46,390,780,538),dy=-124)
        p.group("abcdef",[(86,267),(334,515),(582,763)],[(38,200),(269,390)])
        p.letter(20,17,"A")
        p.letter(20,258,"B")
        for x,label,axis in zip((176,424,672),("Adapted Martini 3","Martini 2.1","Martini 2.1 · KFF"),
                                ("Δ spacing (nm)","Δ sharing (pp)","Δ retention (pp)")):
            p.key(x,17,label,13,True)
            p.key(x-143,331,axis,12.6,False,90)
    elif n in (5,6):
        src = Image.open(MS/PLATES[n][0])
        height = src.height * 780 / src.width
        p = Plate(n,780,height)
        p.tile((0,0,780,height))
        if n==5:
            p.group("abcd",[(69,395),(434,760)],[(30,320),(341,462)])
        else:
            p.group("ab",[(73,388),(457,771)],[(36,248)])
    elif n == 7:
        p = Plate(n,780,233)
        p.tile((0,35,780,209))
        for letter,x,denom in (("a",300,"contacting pairs"),("b",626,"all pairs")):
            p.letter(x-130,19,letter)
            p.key(x,221,f"Change among {denom} (pp)")
        p.group("ab",[(164,436),(490,762)],[(42,186)])
    elif n == 8:
        p = Plate(n,780,567)
        p.tile((450,1,700,23),dx=-185,dy=2)
        p.tile((0,62,780,282),dy=-7)
        p.tile((0,322,780,565),dy=-9)
        for i,x in enumerate((14,406)):
            p.letter(x,39,"ab"[i])
            p.key(x+42,39,("515.5 ns","517.5 ns")[i],13.5,True)
            p.letter(x,297,"cd"[i])
        p.group("abcd",[(8,382),(400,774)],[(55,275),(313,556)])
    elif n == 10:
        p = Plate(n,780,486)
        p.tile((600,10,765,39),dx=-290,dy=-7)
        p.tile((0,90,780,268),dy=-25)
        p.tile((0,321,780,517),dy=-35)
        p.group("abcd",[(86,377),(468,760)],[(70,215),(292,437)])
        for i,x in enumerate([38,420]):
            p.letter(x,49,"ab"[i])
            p.letter(x,270,"cd"[i])
            p.key(x+194,49,("0–50 ns","50–350 ns")[i],13.5,True)
    elif n == 11:
        p = Plate(n,810,779)
        p.tile((530,8,768,40),dx=-190,dy=-7)
        p.tile((0,66,780,800),dx=27,dy=-26)
        p.key(17,394,"Peptides in cluster (%)",14,False,90)
        p.group("abcdefghijkl",[(159,353),(379,573),(599,793)],
                [(70,202),(241,373),(413,545),(584,716)])
    elif n == 12:
        p = Plate(n,815,438)
        p.tile((127,30,161,56),dx=153,dy=-26)
        p.tile((311,30,342,56),dx=108,dy=-26)
        p.key(317,17,"A: both on",12.6,ha="left")
        p.key(456,17,"H: aromatic term off",12.6,ha="left")
        p.tile((0,90,780,250),dx=32,dy=-21)
        p.tile((0,276,780,451),dx=32,dy=-18)
        for i,seq in enumerate(["WFD","KWW"]):
            p.key(15,141+i*187,seq,14,True,90)
            for j in range(3):
                p.letter(93+j*254,50+i*188,"abcdef"[3*i+j])
                if i==0:
                    p.key(185+j*254,50,f"Packing {j+1}",13.5,True)
        p.group("abcdef",[(89,282),(343,536),(597,790)],[(75,207),(262,394)])
    elif n == 13:
        p = Plate(n,780,446)
        p.tile((0,32,309,441),omit=[(56,219,220,235.6)])
        p.tile((315,43,780,206))
        p.tile((315,239,780,399))
        p.letter(62,16,"a")
        p.letter(62,228,"b")
        p.letter(327,16,"c")
        for y,seq in ((16,"KWW"),(228,"WFD")):
            p.key(101,y,seq,13.5,True)
        for x,key,color in zip([397,550,703],["A","H","OFF"],[INK,"#993563","#826600"]):
            for y in (217,410):
                p.key(x,y,key,13,True,color=color)
        p.group("ab",[(62,292)],[(57,206),(248,397)])
        p.group("defghi",[(326,468),(479,621),(632,774)],[(56,203),(248,395)])
    elif n == 18:
        p = Plate(n,868,523)
        p.tile((325,5,845,31),dx=-148)
        for i,base in enumerate((73,342)):
            dy=-20-10*i
            y0=base-3
            y1=base+190
            p.tile((0,y0,850,base+211),dx=17,dy=dy,omit=[
                (52,y0,94,y1),(361,y0,408,y1),
                (480,y0,521,y1),(788,y0,838,y1)])
            for j in (0,1):
                p.letter(16+j*427,base+dy-11,"abcd"[2*i+j])
                label=("Shared fraction, O (%)","Largest cluster, G (%)",
                       "Partners per peptide, U","One-site partners, U − I")[2*i+j]
                p.key(12+j*427,base+dy+94,label,13,angle=90)
        p.group("abcd",[(64,422),(490,848)],[(57,236),(316,505)])
    elif n == 19:
        p = Plate(n,850,828)
        p.tile((609,4,836,32),dx=-292)
        p.tile((0,65,850,271),dy=-11,omit=[
            (328,83,369,101),(305,126,345,144),(261,169,301,186),(377,211,418,229),
            (747,83,786,101),(534,126,574,144),(610,169,650,186),(607,211,646,229)])
        p.tile((0,362,850,589),dy=-52,omit=[
            (340,415,422,522),(752,418,836,517)])
        p.tile((380,608,836,638),dy=-52)
        p.tile((0,643,840,879),dy=-54,omit=[(778,645,835,844)])
        for j,x in enumerate([270,682]):
            p.letter(x-245,44,"ab"[j])
            p.key(x,278,"Δ neighbors per peptide (H − A)",14)
            p.letter(x-245,307,"cd"[j])
            for y,value,col in [(384+3*j,"Largest","#354f68"),(442-11*j,"Second largest","#057764")]:
                p.key(x+74,y,value,12.3,True,color=col,ha="left")
        p.letter(25,570,"e")
        p.group("ab",[(119,422),(530,834)],[(61,232)])
        p.group("cd",[(119,339),(530,750)],[(321,487)])
        p.group("e",[(119,768)],[(596,796)])
    elif n == 20:
        p = Plate(n,858,543)
        p.tile((665,1,848,30),dx=-198)
        p.tile((0,56,280,149),dy=-8)
        p.tile((281,57,850,213),dy=-8)
        p.tile((630,228,848,268),dx=-306,dy=6)
        p.tile((0,314,850,530),dy=-21)
        p.letter(13,29,"a")
        p.letter(296,29,"b")
        p.key(468,219,"Triangle closure (%)")
        p.key(731,219,"Largest cluster (%)")
        for j,label in enumerate(("Δ neighbors per peptide","Δ triangle closure (pp)","Δ largest cluster (pp)")):
            p.letter(76+j*265,280,"cde"[j])
            p.key(188+j*265,526,label,14)
        p.group("a",[(14,266)],[(49,141)])
        p.group("uv",[(363,573),(626,836)],[(54,178)])
        p.group("cde",[(72,306),(337,571),(602,836)],[(299,485)])
    elif n == 21:
        p = Plate(n,926,734)
        p.tile((629,2,844,31),dx=-264)
        for j,(l,r,x,metric) in enumerate(((0,284,57,"Trp–Phe spacing (nm)"),
                                           (290,562,334,"Shared partners (%)"),
                                           (571,849,611,"Largest cluster (%)"))):
            dx=25+j*25
            p.tile((l,64,r,227),dx=dx,dy=-5)
            p.letter(x+dx-3,43,"abc"[j])
            p.key(16+302*j,135,metric,13.2,angle=90)
        p.tile((309,228,573,248),dx=26,dy=3)
        p.tile((140,260,176,291),dx=173,dy=1)
        p.tile((340,260,373,291),dx=113,dy=1)
        p.key(357,275,"A: both on",13.2,ha="left")
        p.key(494,275,"H: aromatic term off",13.2,ha="left")
        p.tile((0,343,850,553),dx=38,dy=-24)
        p.tile((429,556,846,582),dx=-174,dy=-19)
        p.tile((0,604,850,756),dx=38,dy=-25,omit=[
            (85,660,141,678),(326,643,382,659),
            (504,678,561,695),(748,670,804,687)])
        for i,x in enumerate((108,528)):
            p.letter(x,303,"de"[i])
            p.key(x+46,303,("WFD","KWW")[i],14,True)
            p.letter(x,574,"fg"[i])
        p.group("abc",[(82,297),(384,599),(686,901)],[(66,203)])
        p.group("defg",[(105,439),(525,859)],[(322,484),(586,705)])
    elif n == 22:
        p = Plate(n,902,432)
        p.tile((690,2,843,32),dx=-280)
        p.tile((0,42,180,64),dx=52)
        p.tile((0,64,850,213),dx=52)
        p.tile((0,236,850,429),dx=52)
        for j,state in enumerate(("retained","removed")):
            p.key(444+307*j,49,"Neighbor terms "+state,14,True)
            p.key(23,134+174*j,"Target terms "+state,13.2,True,90)
        p.group("abcd",[(305,582),(613,890)],[(65,201),(239,375)])
    elif n == 23:
        p = Plate(n,850,778)
        p.tile((9,39,416,264),dy=-4)
        p.tile((440,39,833,181),dy=-4)
        p.tile((443,208,564,258),dx=137,dy=-9)
        p.tile((9,312,205,447),dy=-8)
        p.tile((222,312,416,465),dy=-8)
        p.tile((435,312,628,447),dy=-8)
        p.tile((648,312,839,465),dy=-8)
        p.tile((9,450,55,465),dx=181,dy=-8)
        p.tile((435,450,524,465),dx=158,dy=-8)
        p.tile((10,518,839,780),dy=-8,omit=[(48,753,241,775)])
        for letter,x,y in zip("abcdefg",[17,442,17,231,442,655,17],[17,17,285,285,285,285,485]):
            p.letter(x,y,letter)
        p.key(53,756,"P(Y₂ | one Y site touches both X sites)",10.8,ha="left")
        p.group("ab",[(10,416),(438,844)],[(35,260)])
        p.group("cdef",[(9,205),(222,418),(435,631),(648,844)],[(304,457)])
        p.group("g",[(10,839)],[(510,769)])
    elif n == 24:
        p = Plate(n,850,531)
        p.tile((0,34,850,238))
        p.tile((0,276,850,497))
        for i,key in enumerate(("ΔX₂","ΔY₂","ΔX₂ − ΔY₂","ΔM")):
            x,y=126+(i%2)*375,19+(i//2)*243
            p.letter(x,y,"abcd"[i])
            p.key(x+166,y,key,15,True)
        p.key(479,514,"Change (percentage points)",14)
        p.group("abcd",[(121,464),(496,838)],[(43,228),(286,471)])
    elif n == 25:
        p = Plate(n,824,389)
        p.tile((0,73,336,400),dy=-45)
        p.tile((393,73,567,400),dx=-13,dy=-45)
        p.tile((628,73,799,400),dx=-26,dy=-45)
        p.key(9,21,"WFD ring spacing (nm)",13,True,ha="left")
        for i,key in enumerate(("Share of all contacts (%)","WFD:WDF sites 2:1 (% in bin)","WFD:WDF sites 1:2 (% in bin)")):
            p.letter(176+219*i,21,"abc"[i])
            p.key(249+219*i,367,key,14)
        p.group("abc",[(170,328),(389,548),(608,767)],[(42,322)])
    elif n == 26:
        p = Plate(n,790,497)
        p.tile((0,69,436,271),dy=-44)
        p.tile((531,69,778,271),dx=-17,dy=-44)
        p.tile((0,358,778,557),dy=-93)
        p.letter(205,24,"a")
        p.letter(530,24,"b")
        p.letter(205,257,"c")
        p.key(315,238,"Within ±30° of CG minimum (%)",14)
        p.key(642,238,"I ≥ 1 (% of all peptide–frames)",14)
        p.key(486,478,"Δ Trp–Trp distance (nm)",14)
        p.group("ab",[(200,430),(525,754)],[(42,194)])
        p.group("c",[(200,771)],[(270,431)])
    else:
        raise ValueError(n)
    return p


if __name__ == "__main__":
    requested = list(map(int, sys.argv[1:])) or list(PLATES)
    for number in requested:
        print("Building",number,flush=True)
        build(number).export()
