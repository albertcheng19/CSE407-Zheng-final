"""Build the ten-slide CSE 407 deck from the supplied Lehigh PowerPoint template."""
import argparse
from html import escape
from io import BytesIO
import json
from pathlib import Path
import re
from statistics import mean

import fitz
from PIL import Image, ImageChops
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt


ROOT = Path(__file__).resolve().parents[2]
ASSETS = Path(__file__).with_name("assets")
FIGURES = ROOT / "report" / "figures"
TALK = Path(__file__).with_name("lehigh_talk.md")
PAPER = "https://psb.stanford.edu/psb-online/proceedings/psb05/chen-b.pdf"
REPO = "https://github.com/albertcheng19/CSE407-Zheng-final"
BROWN, NAVY, BLUE = "502D0E", "12354C", "66B0FF"
INK, SUB, PALE, CREAM, WHITE = "272424", "574D46", "D1E9E8", "F6F1EB", "FFFFFF"
TEAL, ORANGE = "00786E", "B8421D"


def shape(slide, x, y, w, h, color, kind=MSO_SHAPE.RECTANGLE):
    item = slide.shapes.add_shape(kind, Inches(x), Inches(y), Inches(w), Inches(h))
    item.fill.solid()
    item.fill.fore_color.rgb = RGBColor.from_string(color)
    item.line.fill.background()
    item.element.xpath("./p:style/a:effectRef")[0].set("idx", "0")
    return item


def text(slide, msg, x, y, w, h, size=14, *, bold=False, color=INK, center=False, link=None):
    item = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    frame = item.text_frame
    frame.word_wrap = True
    frame.vertical_anchor = MSO_ANCHOR.TOP
    frame.margin_left = frame.margin_right = frame.margin_top = frame.margin_bottom = 0
    for i, line in enumerate(msg.split("\n")):
        p = frame.paragraphs[0] if i == 0 else frame.add_paragraph()
        p.alignment = PP_ALIGN.CENTER if center else PP_ALIGN.LEFT
        p.space_before = p.space_after = Pt(0)
        p.line_spacing = 1.10
        r = p.add_run()
        r.text = line
        r.font.name = "Inter"
        r.font.size = Pt(size)
        r.font.bold = bold
        r.font.color.rgb = RGBColor.from_string(color)
    if link:
        item.click_action.hyperlink.address = link
    return item


def image(slide, source, x, y, w, h):
    if source.suffix == ".pdf":
        with fitz.open(source) as doc:
            pix = doc[0].get_pixmap(matrix=fitz.Matrix(2.7, 2.7), alpha=False)
            art = Image.frombytes("RGB", (pix.width, pix.height), pix.samples)
    else:
        with Image.open(source) as file:
            art = file.convert("RGB")
    bg = Image.new("RGB", art.size, "white")
    box = ImageChops.difference(art, bg).convert("L").point(lambda v: 255 if v > 24 else 0).getbbox()
    if box:
        a,b,c,d = box
        art = art.crop((max(a-10,0),max(b-10,0),min(c+10,art.width),min(d+10,art.height)))
    factor = min(w / art.width, h / art.height)
    dw, dh = art.width * factor, art.height * factor
    payload = BytesIO()
    art.save(payload, format="PNG")
    payload.seek(0)
    return slide.shapes.add_picture(payload, Inches(x+(w-dw)/2), Inches(y+(h-dh)/2), Inches(dw), Inches(dh))


def head(slide, section, claim):
    text(slide, section, .54, .29, 8.9, .18, 9, bold=True, color=SUB)
    text(slide, claim, .54, .53, 8.94, .56, 27, bold=True, color=BROWN)


def foot(slide, msg, link=None):
    text(slide, msg, .54, 5.19, 8.66, .22, 8.5, color=SUB, link=link)


def cell(slide, x, y, w, label, body, color=CREAM):
    shape(slide, x, y, w, 1.37, color)
    text(slide,label,x+.15,y+.12,w-.30,.27,12.8,bold=True,color=BROWN)
    text(slide,body,x+.15,y+.43,w-.30,.84,11.8)


def chip(slide, x, y, w, value, caption, color=PALE):
    shape(slide,x,y,w,.69,color)
    text(slide,value,x+.12,y+.09,w-.24,.27,16,bold=True,color=NAVY)
    text(slide,caption,x+.12,y+.40,w-.24,.18,8.7,color=SUB)


def representation_chart(slide, work):
    analysis_file = work / "pipeline_v5" / "extension_analysis.json"
    rows = json.loads(analysis_file.read_text(encoding="utf-8"))["metrics"]
    models = (("ca", "Cα"), ("cb", "Cβ"), ("sc", "Centroid"),
              ("tip", "Representative atom"), ("dual", "Cα + centroid"))
    x_axis, width = 2.20, 3.05
    text(slide, "Modern cohort · family macro-AUC", .57, 1.39, 5.50, .30, 14, bold=True, color=BROWN)
    for i, (rep, label) in enumerate(models):
        values = [r["auc"] for r in rows if r["cohort"] == "main" and r["representation"] == rep]
        if len(values) != 12:
            raise ValueError(f"Expected 12 modern families for {rep}, found {len(values)}")
        auc = mean(values)
        y = 1.88 + i*.36
        color = TEAL if rep == "ca" else ORANGE if rep == "sc" else SUB
        text(slide, label, .57, y-.085, 1.54, .20, 10.4, bold=rep in {"ca", "sc"}, color=color)
        shape(slide, x_axis, y, width, .012, "D7D0C9")
        dot_x = x_axis + width*(auc-.75)/.20
        shape(slide, dot_x-.039, y-.034, .078, .078, color, MSO_SHAPE.OVAL)
        text(slide, f"{auc:.4f}", 5.44, y-.085, .59, .20, 10.1, bold=True, color=color)
    for i, n in enumerate((.75, .80, .85, .90, .95)):
        text(slide, f"{n:.2f}", x_axis+width*i/4-.17, 3.62, .34, .19, 8.4, color=SUB, center=True)


def build(template, poster, output, work):
    deck = Presentation(template)
    if (deck.slide_width, deck.slide_height) != (Inches(10), Inches(5.625)):
        raise ValueError("Expected the Lehigh 16:9 PowerPoint template")
    for slide_id in list(deck.slides._sldIdLst):
        deck.part.drop_rel(slide_id.rId)
        deck.slides._sldIdLst.remove(slide_id)

    def slide(layout=1):
        page = deck.slides.add_slide(deck.slide_layouts[layout])
        for placeholder in list(page.placeholders):
            placeholder.element.getparent().remove(placeholder.element)
        return page

    s = slide(0)
    text(s,"CSE 407  /  Structural Bioinformatics",.79,.64,8.4,.32,16,bold=True,color=BLUE,center=True)
    text(s,"Reproducing\nMatch Augmentation",.77,1.08,8.46,1.72,48,bold=True,color=WHITE,center=True)
    text(s,"From evolutionary rankings to biochemical validation",.82,2.92,8.36,.30,19,color=BLUE,center=True)
    text(s,"ORIGINAL PAPER  ·  CHEN ET AL.  ·  PSB 2005",1.25,3.49,7.5,.22,10,bold=True,color=BLUE,center=True)
    text(s,"Algorithms for Structural Comparison\nand Statistical Analysis of 3D Protein Motifs",
         1.25,3.76,7.5,.56,15,color=WHITE,center=True,link=PAPER)
    text(s,"Ruizhe Zheng · Lehigh University",.75,4.57,8.5,.27,13,color=WHITE,center=True)

    s = slide()
    head(s,"ORIGINAL PAPER  /  HYPOTHESES","What does evolutionary ranking buy us?")
    for x, title, fill in [(.54,"H₁ · Paper's alternative hypotheses",CREAM),(5.10,"H₀ · Competing null hypotheses",PALE)]:
        shape(s,x,1.31,4.36,3.34,fill)
        text(s,title,x+.19,1.49,3.98,.35,15.5,bold=True,color=BROWN)
    h = [
        (.73, "Search work", "ET-guided order reduces search work while retaining cognate-site recovery.",
         "Geometric rarity", "Cognate sites fit more closely and occupy rarer LRMSD tails than background matches."),
        (5.29, "Search work", "ET ordering provides no systematic advantage with geometry and residue labels fixed.",
         "Geometric rarity", "Cognate matches show no systematic shift toward lower LRMSD or smaller tail probabilities."),
    ]
    for x,a,b,c,d in h:
        text(s,a,x,2.08,3.92,.25,13,bold=True,color=NAVY)
        text(s,b,x,2.42,3.88,.59,15)
        text(s,c,x,3.40,3.92,.25,13,bold=True,color=NAVY)
        text(s,d,x,3.74,3.88,.77,14.5)
    foot(s,"Testable formulations of Chen et al. (2005), Introduction and Sections 2–3.",PAPER)

    s=slide()
    head(s,"ORIGINAL PAPER  /  METHOD","Match Augmentation and rarity estimation")
    cols=(.54,3.64,6.74)
    items=[
        ("1  Define the motif","BLAST family → MSA → ET ranks and alternate labels. Select 4–9 site Cα positions."),
        ("2  Enumerate seed triangles","Use the top three ranks. Find distinct, label-compatible target triangles with pair distances within 2ε."),
        ("3  Fit and retain seeds","Minimize LRMSD by rigid fit. Require every seed residual within ε = 3 Å. Keep the 30 best seeds."),
        ("4  Extend by rank","Project the next residue. Test nearby labels, refit and require new residual < ε. Backtrack."),
        ("5  Select and verify","Return the lowest-LRMSD complete mapping. Verify the cognate positions and compare other families."),
        ("6  Estimate rarity","Fit Gaussian KDE to PDB scores with Sheather–Jones bandwidth. Integrate the lower tail."),
    ]
    for i,(title,content) in enumerate(items):
        cell(s,cols[i%3],1.32+1.57*(i//3),2.72,title,content,PALE if i==5 else CREAM)
        if i%3!=2:
            text(s,"→",cols[i%3]+2.76,1.82+1.57*(i//3),.29,.32,15,bold=True,color=SUB,center=True)
    text(s,"Reimplementation: 6 Å candidate vicinity, full-match residual check and explicit unresolved outcomes.",
         .56,4.55,8.86,.29,12.5,bold=True,color=NAVY)
    foot(s,"Original workflow: Chen et al. (2005), Sections 2.1–2.4 and 3.1–3.2.",PAPER)

    s=slide()
    head(s,"DATASET DESIGN","Original targets, modern reference")
    for x,w,label,value,cap in [
        (.54,2.74,"Motifs retained","12","71 original positions, ranks and labels"),
        (3.61,2.74,"Original homolog targets","73","Also searched as other-family targets"),
        (6.69,2.77,"Modern chain/model records","64,602","All chains and models in 27,636 entries"),
    ]:
        chip(s,x,1.36,w,value,label)
        text(s,cap,x,2.16,w,.58,11,color=SUB)
    for x,title,lines in [
        (.54,"What I replaced","Original answer key and alignments unavailable. Fixed later family alignments and positional evidence before searching."),
        (3.61,"Why use modern data?","The 2003 byte inventory was unavailable. The paper counted 55,305 split structures from that snapshot."),
        (6.69,"What is excluded?","The frozen modern panel omits entries outside X-ray ≤2 Å and R-free ≤0.25 and unavailable coordinate files."),
    ]:
        text(s,title,x,2.98,2.75,.31,15,bold=True,color=BROWN)
        text(s,lines,x,3.46,2.74,1.29,14)
    foot(s,"The quality filter supports side-chain comparison. No protein-chain filtering was applied inside selected structures.")

    s=slide()
    head(s,"REPRODUCTION  /  GEOMETRY","Homologs generally match more closely")
    text(s,"Published Figure 2",.55,1.28,4.35,.29,14,bold=True,color=BROWN,center=True,link=PAPER)
    text(s,"Reproduced Cα search",5.07,1.28,4.39,.29,14,bold=True,color=BROWN,center=True)
    image(s,ASSETS/"original-figure2.png",.60,1.70,4.29,2.21)
    image(s,ASSETS/"current-figure2.pdf",5.12,1.70,4.29,2.21)
    chip(s,.61,4.11,4.24,"69/73","Reported exact cognate correspondences",CREAM)
    chip(s,5.16,4.11,4.23,"61/73  ·  AUC 0.9082","Confirmed exact mappings and family macro-AUC")
    foot(s,"The figures display finite LRMSDs. Exact correspondence requires all mapped residue indices to agree.")

    s=slide()
    head(s,"REPRODUCTION  /  SAMPLING & SIGNIFICANCE","Reference shape and geometric rarity")
    text(s,"Published",2.12,1.19,2.48,.23,11.2,bold=True,color=SUB,center=True)
    text(s,"Reproduced",4.77,1.19,2.48,.23,11.2,bold=True,color=SUB,center=True)
    shape(s,.54,1.55,8.94,1.59,CREAM)
    shape(s,.54,3.26,8.94,1.66,PALE)
    text(s,"Figure 3\n5% sampling",.69,1.72,1.38,.51,12.6,bold=True,color=BROWN)
    text(s,"3lzt\nCα density",.69,2.44,1.38,.49,10.3,color=SUB)
    text(s,"Figure 4\nRarity",.69,3.43,1.38,.51,12.6,bold=True,color=BROWN)
    text(s,"Homologs and\nother families",.69,4.15,1.38,.49,10.3,color=SUB)
    for src,x,y in [
        (ASSETS/"original-figure3.png",2.12,1.62),(ASSETS/"current-figure3.pdf",4.77,1.62),
        (ASSETS/"original-figure4.png",2.12,3.36),(ASSETS/"current-figure4.pdf",4.77,3.36)
    ]:
        shape(s,x,y,2.48,1.42,WHITE)
        image(s,src,x+.03,y+.02,2.42,1.38)
    text(s,"0.0330 at 5%\n0.0227 at 10%",7.42,1.79,1.80,.49,13,bold=True,color=NAVY)
    text(s,"Worst model’s 95th-\npercentile CDF error",7.42,2.43,1.84,.51,9.4,color=SUB)
    text(s,"57/71 homologs\nat 0.01%–1%",7.42,3.46,1.87,.46,12.6,bold=True,color=NAVY)
    text(s,"352/365 other-family\nabove 10%",7.42,4.16,1.91,.49,10.8,color=SUB)
    foot(s,"Sampling used 5,000 whole-entry draws per fraction. Rarity estimates exclude the source and target entries.")

    s=slide()
    head(s,"EXTENSION  /  SEARCH ORDER & REPRESENTATION","ET saved work. Centroids gave no clear gain.")
    representation_chart(s,work)
    chip(s,.57,4.15,5.44,"ΔAUC −0.0372  ·  Holm p = 0.3125","Centroid vs. Cα across the paired modern families")
    text(s,"Isolating ET order",6.35,1.39,3.04,.29,15,bold=True,color=BROWN)
    text(s,"2.74M vs. 6.56M nodes",6.35,1.86,3.04,.27,16,bold=True,color=NAVY)
    text(s,"ET vs. eight shuffled orders. Same engine, labels and coordinates. Holm p = 0.0015.",6.35,2.23,3,.76,12.7)
    text(s,"Testing five representations",6.35,3.25,3.05,.29,14.5,bold=True,color=BROWN)
    text(s,"224 sequence–family candidates\n60 reference score distributions\n3,876,120 model–chain searches",6.35,3.71,3.02,1.0,13)
    foot(s,"The timing comparison with Geometric Hashing was outside this reproduction.")

    s=slide()
    head(s,"EXTENSION  /  MLE 3D PRODUCT TRANSFER","An exact site fit can misplace the product")
    image(s,poster,.44,1.27,5.89,3.51)
    text(s,"●  Observed target   ●  Transferred source",.58,4.87,5.88,.21,9.5,color=SUB)
    # Match the bullet legend to the two molecular layers.
    legend=s.shapes[-1].text_frame.paragraphs[0]
    legend.runs[0].text=""
    for label,color in [("●  Observed target     ",TEAL),("●  Transferred source     ",ORANGE),("– –  O6 displacement",SUB)]:
        run=legend.add_run();run.text=label;run.font.name="Inter";run.font.size=Pt(9.5);run.font.color.rgb=RGBColor.from_string(color)
    text(s,"Cross-mechanism case",6.45,1.40,2.99,.27,15,bold=True,color=BROWN)
    text(s,"3DGB/A → 3DG7/A",6.45,1.79,3.00,.29,14,color=NAVY)
    text(s,"Shown: 0.27 Å fit, 8.52 Å O6 gap",6.45,2.09,3.00,.15,8.2,color=SUB)
    chip(s,6.45,2.25,3.00,"0.25–0.27 Å","Cα LRMSD across cross-mechanism fits",CREAM)
    chip(s,6.45,3.08,3.00,"8.50–8.64 Å","Carbonyl O6 error across those fits",PALE)
    text(s,"Same-enzyme Cα controls: 0.11–0.20 Å O6 error.",6.45,4.02,2.94,.64,13)
    text(s,"Chrome demo · mle_viewer.html  /  Protein-only fit; deposited product scored the transfer.",
         .54,5.19,7.20,.22,8.5,color=SUB)
    text(s,"Sakai et al. (2009)",7.72,5.19,1.47,.22,8.5,color=SUB,link="https://doi.org/10.1021/bi802277h")

    s=slide()
    head(s,"EXTENSION  /  LDH–MDH KINETICS","Three methods missed the dual-activity case")
    image(s,FIGURES/"ldh_specificity.pdf",.55,1.41,5.75,3.35)
    text(s,"Cluster-weighted mean error",6.43,1.37,3.02,.35,14.2,bold=True,color=BROWN)
    for y,label,value in [(1.96,"Global sequence","6.32"),(2.37,"Cα core","7.93"),(2.78,"Cα + pocket","6.42")]:
        text(s,label,6.43,y,2.04,.24,13,color=INK)
        text(s,value,8.54,y,.85,.24,13,bold=True,color=NAVY)
    text(s,"Log₁₀ units. Holm-adjusted p = 1.00 for both pocket comparisons.",6.43,3.31,2.98,.67,11.5,color=SUB)
    text(s,"L. pentosus measured ratio: 2.19. All three models missed this near-balanced case.",6.43,4.11,2.94,.72,12.7,bold=True,color=NAVY)
    foot(s,"Four wild-type proteins with measured pyruvate/oxaloacetate efficiency ratios. Three clusters held out at 60% identity.")

    s=slide(2)
    text(s,"TAKEAWAYS",.57,.35,8.84,.24,10,bold=True,color=BLUE)
    text(s,"Geometry helps locate a site",.57,.66,8.83,.56,30,bold=True,color=WHITE)
    for x,name,summary in [
        (.58,"What I reproduced","Homolog LRMSD separation and 61/73 exact correspondences.\n\nFive-percent sampling stability and lower geometric p values for homologs."),
        (5.16,"What I extended","Modern all-chain reference, ET order control and five representations.\n\nMLE product-pose transfer and cluster-held-out LDH/MDH substrate preference."),
    ]:
        text(s,name,x,1.60,4.17,.34,17,bold=True,color=BLUE)
        text(s,summary,x,2.08,4.14,1.93,15,color=WHITE)
    text(s,"Functional transfer needs independent biochemical validation.",.58,4.34,8.83,.36,17,bold=True,color=WHITE)
    text(s,"Project repository  ·  python runProject.py",.58,5.07,8.58,.25,11,color=BLUE,link=REPO)

    sections = re.split(r"(?m)^## ", TALK.read_text(encoding="utf-8").strip())[1:]
    if len(sections) != len(deck.slides) or len(sections) != 10:
        raise ValueError("Each slide must have a timed speaking section")
    for s, notes in zip(deck.slides, sections):
        s.notes_slide.notes_text_frame.text = notes.strip()
    deck.core_properties.title = "Reproducing Match Augmentation"
    deck.core_properties.subject = "CSE 407 Structural Bioinformatics"
    deck.core_properties.author = "Ruizhe Zheng"
    deck.core_properties.keywords = "Match Augmentation, Evolutionary Trace, structure, CSE 407"
    deck.save(output)
    return sections


def speaker_pdf(sections, output):
    css = """
    body {font-family:sans-serif; font-size:11pt; color:#272424; line-height:1.25}
    h1 {font-size:22pt; color:#502d0e; margin:0 0 4pt}
    h2 {font-size:13pt; color:#502d0e; margin:11pt 0 4pt}
    p {margin:0 0 7pt}
    .author {color:#574d46; margin-bottom:14pt}
    .cue {color:#12354c; font-style:italic}
    """
    page = fitz.paper_rect("letter")
    area = page + (46, 41, -46, -41)
    writer = fitz.DocumentWriter(str(output))
    for start, end in ((0, 3), (3, 6), (6, 8), (8, 10)):
        parts = ["<h1>Reproducing Match Augmentation</h1>"] if start == 0 else []
        parts.append("<p class='author'>Ruizhe Zheng · CSE 407 · 15-minute speaker script</p>")
        for section in sections[start:end]:
            heading, *body = section.split("\n\n")
            parts.append(f"<h2>{escape(heading)}</h2>")
            for block in body:
                style = " class='cue'" if block.startswith("[") else ""
                parts.append(f"<p{style}>{escape(block)}</p>")
        story = fitz.Story(html="".join(parts), user_css=css)
        more, _ = story.place(area)
        if more:
            raise ValueError(f"Speaker notes for slides {start+1}–{end} overflowed the page")
        device = writer.begin_page(page)
        story.draw(device)
        writer.end_page()
    writer.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--template", type=Path, required=True)
    parser.add_argument("--poster", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--work", type=Path, default=ROOT / "outputs/quick",
                        help="Completed project output directory for representation metrics")
    parser.add_argument("--speaker-pdf", type=Path)
    args = parser.parse_args()
    sections = build(args.template, args.poster, args.output, args.work)
    if args.speaker_pdf:
        speaker_pdf(sections, args.speaker_pdf)
