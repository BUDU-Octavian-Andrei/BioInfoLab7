#!/usr/bin/env python3
"""Restriction digest and agarose gel electrophoresis simulator.

Input : a DNA sequence to be digested (NCBI accession, FASTA file or pasted
        text) and restriction enzymes (name, recognized sequence, cleavage site).
Output: 1) the number of cleavages for each restriction enzyme
        2) the cleavage positions and fragment lengths
        3) a simulated electrophoresis gel with one lane per enzyme
        ... and the same for combinations of enzymes (double, triple digests)

Run without arguments to open the GUI, or with --accession / --fasta for
command-line use, e.g.

    python restriction_digest.py --accession NC_001416 --gel gel.png
    python restriction_digest.py --fasta genome.fasta -e EcoRI TaqI --custom EcoRV=GAT^ATC
    python restriction_digest.py --fasta genome.fasta -e EcoRI BamHI HindIII --combine pairs
"""

import argparse
import bisect
import itertools
import re
import textwrap
import threading
from collections import defaultdict
import urllib.parse
import urllib.request
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

# The cleavage site is marked with '^' on the 5'->3' strand, like the
# triangles on the board: EcoRI 5'-G^AATTC-3' cuts between G and A.
ENZYMES = {
    "EcoRI": "G^AATTC",
    "BamHI": "G^GATCC",
    "HindIII": "A^AGCTT",
    "TaqI": "T^CGA",
    "HaeIII": "GG^CC",
}
DEFAULT_ENZYMES = ["EcoRI", "BamHI", "HindIII"]

# Which groups of enzymes are digested together, besides each enzyme alone
COMBINE_MODES = {
    "none": "Single enzymes only",
    "pairs": "Singles + every pair (double digests)",
    "all": "Singles + every combination",
    "together": "Singles + all enzymes together",
}

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "[AG]", "Y": "[CT]", "S": "[CG]", "W": "[AT]", "K": "[GT]", "M": "[AC]",
    "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]", "N": "[ACGT]",
}
COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")

# Marker lane (bp), a typical wide-range DNA ladder
LADDER = [20000, 10000, 7000, 5000, 4000, 3000, 2000, 1500, 1000, 700, 500, 300, 200, 100]
# Resolving range of the simulated gel: smaller fragments run off the bottom,
# larger ones all pile up just below the wells.
GEL_MIN_BP, GEL_MAX_BP = 75, 40000
GEL_WELLS = 15  # per gel, including the marker lane

NCBI_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


@dataclass
class Enzyme:
    name: str
    site: str  # recognized sequence, 5'->3'
    cut: int   # the top strand is cut after this many bases of the site

    @classmethod
    def parse(cls, name, notation):
        """Build an enzyme from caret notation, e.g. Enzyme.parse("EcoRI", "G^AATTC")."""
        name, notation = name.strip(), notation.strip().upper()
        if not name:
            raise ValueError("The enzyme needs a name.")
        if notation.count("^") != 1:
            raise ValueError(f"{name}: mark the cleavage site with one '^', e.g. G^AATTC")
        site = notation.replace("^", "")
        if not site or set(site) - IUPAC.keys():
            raise ValueError(f"{name}: '{site}' is not a valid recognition sequence")
        return cls(name, site, notation.index("^"))

    @property
    def notation(self):
        return f"{self.site[:self.cut]}^{self.site[self.cut:]}"

    @property
    def palindromic(self):
        return self.site == reverse_complement(self.site)

    def end_type(self):
        """Blunt or sticky ends (palindromic sites only)."""
        bottom_cut = len(self.site) - self.cut
        if self.cut == bottom_cut:
            return "blunt ends"
        lo, hi = sorted((self.cut, bottom_cut))
        prime = "5'" if self.cut < bottom_cut else "3'"
        return f"sticky ends, {prime} overhang {self.site[lo:hi]}"

    def diagram(self):
        """Both strands after cutting, as drawn on the board (palindromic sites only)."""
        bottom_cut = len(self.site) - self.cut
        comp = self.site.translate(COMPLEMENT)
        left = ("5'---" + self.site[:self.cut], "3'---" + comp[:bottom_cut])
        right = (self.site[self.cut:] + "---3'", comp[bottom_cut:] + "---5'")
        lw, rw = max(map(len, left)), max(map(len, right))
        return [l.ljust(lw) + "    " + r.rjust(rw) for l, r in zip(left, right)]


def site_regex(site):
    # Zero-width lookahead so overlapping sites (e.g. GGCCGGCC) are all found
    return re.compile("(?=" + "".join(IUPAC[base] for base in site) + ")")


def find_sites(seq, enzyme, circular=False):
    """Recognition sites as sorted (site start, cut position) pairs.

    Both are 0-based on the top strand; the cut position is the number of
    bases left of the cut.
    """
    n, size = len(seq), len(enzyme.site)
    text = seq + seq[:size - 1] if circular else seq  # sites spanning the origin
    targets = [(enzyme.site, enzyme.cut)]
    if not enzyme.palindromic:
        # The site can also sit on the bottom strand, read in the other direction
        targets.append((reverse_complement(enzyme.site), size - enzyme.cut))
    sites = set()
    for site, cut in targets:
        for match in site_regex(site).finditer(text):
            start = match.start()
            if start >= n:
                continue
            pos = (start + cut) % n if circular else start + cut
            if circular or 0 < pos < n:
                sites.add((start, pos))
    return sorted(sites)


def enzyme_combinations(enzymes, mode="all"):
    """Groups of two or more enzymes to digest with at the same time."""
    if mode == "none" or len(enzymes) < 2:
        return []
    if mode == "together":
        return [list(enzymes)]
    sizes = [2] if mode == "pairs" else range(2, len(enzymes) + 1)
    return [list(group) for k in sizes for group in itertools.combinations(enzymes, k)]


def overlapping_sites(sites_a, len_a, sites_b, len_b):
    """(start a, start b) of recognition sites of two enzymes that share bases."""
    starts_b = [start for start, _ in sites_b]
    pairs = []
    for start, _ in sites_a:
        lo = bisect.bisect_left(starts_b, start - len_b + 1)
        hi = bisect.bisect_left(starts_b, start + len_a)
        pairs += [(start, other) for other in starts_b[lo:hi]]
    return pairs


def fragments(cuts, n, circular=False):
    """Fragments as (start, end, length) with 1-based inclusive coordinates."""
    if not cuts:
        return [(1, n, n)]
    if circular:
        frags = [(a + 1, b, b - a) for a, b in zip(cuts, cuts[1:])]
        frags.append((cuts[-1] + 1, cuts[0] or n, n - cuts[-1] + cuts[0]))  # across the origin
        return frags
    bounds = [0, *cuts, n]
    return [(a + 1, b, b - a) for a, b in zip(bounds, bounds[1:])]


def parse_fasta(text, default_name="sequence"):
    """Records of FASTA (or raw sequence) text as [(name, sequence), ...]."""
    text = text.strip()
    if not text.startswith(">"):
        text = f">{default_name}\n{text}"
    records = []
    for chunk in text[1:].split("\n>"):
        header, _, body = chunk.partition("\n")
        seq = re.sub(r"[^A-Za-z]", "", body).upper().replace("U", "T")
        bad = set(seq) - IUPAC.keys()
        if bad:
            raise ValueError(f"Not a DNA sequence (unexpected letters: {''.join(sorted(bad))}).")
        if seq:
            records.append((header.strip() or default_name, seq))
    if not records:
        raise ValueError("No sequence found.")
    return records


def describe(records, source):
    """Display name: the header of a single record, else the source and record count."""
    return records[0][0] if len(records) == 1 else f"{source} ({len(records)} records)"


def fetch_ncbi(accession):
    """Download nucleotide records from NCBI as [(name, sequence), ...]."""
    query = urllib.parse.urlencode({
        "db": "nuccore", "id": accession, "rettype": "fasta", "retmode": "text",
        "tool": "restriction_digest",
    })
    with urllib.request.urlopen(f"{NCBI_EFETCH}?{query}", timeout=120) as response:
        text = response.read().decode()
    if not text.startswith(">"):
        raise ValueError(f"NCBI returned no sequence for '{accession}'.")
    return parse_fasta(text, accession)


def _wrap_numbers(numbers, limit, indent, label=""):
    shown = "  ".join(f"{x:,}" for x in numbers[:limit])
    if len(numbers) > limit:
        shown += f"  ... ({len(numbers) - limit:,} more)"
    return textwrap.fill(shown, width=100, initial_indent=indent + label,
                         subsequent_indent=indent + " " * len(label))


def analyse(name, records, enzymes, circular=False, combine="all", max_rows=200):
    """Digest every record with each enzyme alone and with combinations of them.

    `records` is [(name, sequence), ...]. Each record (e.g. a contig of a draft
    genome) is digested as a separate molecule, so no fragment spans two records.
    Returns the text report and the gel lanes as [(label, fragment sizes), ...],
    which are lanes 1, 2, 3... in the report.
    """
    ids = [header.split()[0] for header, _ in records]
    lengths = [len(seq) for _, seq in records]
    multi = len(records) > 1
    sites = {e.name: [find_sites(seq, e, circular) for _, seq in records] for e in enzymes}
    cut_sets = {e.name: [{cut for _, cut in found} for found in sites[e.name]] for e in enzymes}
    groups = [[e] for e in enzymes] + enzyme_combinations(enzymes, combine)
    labels = ["Uncut"] + [" + ".join(e.name for e in group) for group in groups]
    width = max(map(len, labels)) + 2
    id_width = max(map(len, ids))

    summary = [f"{'Lane':>4}  {'Enzyme(s)':<{width}}{'Site':<10}{'Cleavages':>10}{'Fragments':>11}",
               f"{1:>4}  {'Uncut':<{width}}{'-':<10}{0:>10}{len(records):>11,}"]
    details, lanes = [], [("Uncut", lengths)]
    for lane, (label, group) in enumerate(zip(labels[1:], groups), 2):
        # A combined digest cuts at every site of every enzyme in the group
        owners, cuts, frags = [], [], []  # per record: cut position -> enzymes cutting there
        for r, n in enumerate(lengths):
            record_owners = defaultdict(list)
            for e in group:
                for cut in cut_sets[e.name][r]:
                    record_owners[cut].append(e.name)
            owners.append(record_owners)
            cuts.append(sorted(record_owners))
            frags += [(r, *f) for f in fragments(cuts[r], n, circular)]
        n_cuts = sum(map(len, cuts))
        sizes = [length for *_, length in frags]
        lanes.append((label.replace(" + ", "+"), sizes))
        combined = len(group) > 1

        site = "-" if combined else group[0].notation
        summary.append(f"{lane:>4}  {label:<{width}}{site:<10}{n_cuts:>10,}{len(frags):>11,}")

        details.append("=" * 72)
        if combined:
            details.append(f"Lane {lane}: {label}   (combined digest)")
        else:
            e = group[0]
            details.append(f"Lane {lane}: {e.name}   5'-{e.notation}-3'"
                           + (f"   ({e.end_type()})" if e.palindromic else ""))
            if e.palindromic:
                details += ["    " + line for line in e.diagram()]
        details.append("=" * 72)
        count = f"Number of cleavages: {n_cuts:,}"
        if combined:
            count += "  (" + " + ".join(f"{e.name} {sum(map(len, cut_sets[e.name])):,}" for e in group) + ")"
            shared = sum(len(names) > 1 for record_owners in owners for names in record_owners.values())
            if shared:
                count += f", {shared:,} positions cut by more than one enzyme"
        details.append(count)
        if n_cuts:
            details.append("Cleavage positions (cut after this nucleotide, 1-based):")
            budget = max_rows
            for r, record_cuts in enumerate(cuts):
                if not record_cuts:
                    continue
                if budget <= 0:
                    details.append("    ... (more in the remaining records)")
                    break
                details.append(_wrap_numbers([c or lengths[r] for c in record_cuts], budget, "    ",
                                             f"{ids[r]}: " if multi else ""))
                budget -= len(record_cuts)

        def cut_by(r, pos):
            names = owners[r].get(pos % lengths[r] if circular else pos)
            return "/".join(names) if names else "sequence end"

        details.append(f"Fragments in sequence order: {len(frags):,}")
        details.append(f"    {'#':>6}  " + (f"{'record':<{id_width}}  " if multi else "")
                       + f"{'start':>11}  {'end':>11}  {'length (bp)':>12}" + ("  ends cut by" if combined else ""))
        for i, (r, start, end, length) in enumerate(frags[:max_rows], 1):
            row = f"    {i:>6}  " + (f"{ids[r]:<{id_width}}  " if multi else "")
            row += f"{start:>11,}  {end:>11,}  {length:>12,}"
            if combined:
                row += f"  {cut_by(r, start - 1)} - {cut_by(r, end)}"
            details.append(row + ("  (across origin)" if start > end else ""))
        if len(frags) > max_rows:
            details.append(f"    ... ({len(frags) - max_rows:,} more fragments)")
        details.append("Fragment sizes as seen on the gel (largest -> smallest):")
        details.append(_wrap_numbers(sorted(sizes, reverse=True), max_rows, "    "))
        lost = sum(s < GEL_MIN_BP for s in sizes)
        if lost:
            details.append(f"    ({lost:,} fragments < {GEL_MIN_BP} bp run off the simulated gel)")
        details.append("")

    overlaps = []
    if any(len(group) > 1 for group in groups):
        overlaps.append("OVERLAPPING SITES OF DIFFERENT ENZYMES")
        overlaps += textwrap.wrap(
            "Where two recognition sites share bases, the enzyme that cuts first can destroy the "
            "other enzyme's site, so a real combined digest may give fewer fragments than "
            "predicted here.", width=90)
        found = False
        for a, b in itertools.combinations(enzymes, 2):
            pairs = [(r, s, t) for r in range(len(records))
                     for s, t in overlapping_sites(sites[a.name][r], len(a.site), sites[b.name][r], len(b.site))]
            if pairs:
                found = True
                overlaps.append(f"  {a.name} & {b.name}: {len(pairs):,} overlapping sites "
                                f"(site start {a.name}/{b.name}, 1-based)")
                shown = "  ".join((f"{ids[r]}:" if multi else "") + f"{s + 1:,}/{t + 1:,}"
                                  for r, s, t in pairs[:max_rows])
                if len(pairs) > max_rows:
                    shown += f"  ... ({len(pairs) - max_rows:,} more)"
                overlaps.append(textwrap.fill(shown, width=100, initial_indent="      ",
                                              subsequent_indent="      "))
        if not found:
            overlaps.append("  None - the selected enzymes' sites never overlap in this sequence.")
        overlaps.append("")

    shape = "circular" if circular else "linear"
    header = [
        f"Sequence : {name}",
        f"Length   : {sum(lengths):,} bp"
        + (f" in {len(records)} records, each digested as a separate {shape} molecule" if multi else f" ({shape})"),
        f"Digests  : {len(enzymes)} single, {len(groups) - len(enzymes)} combined "
        f"({COMBINE_MODES[combine].lower()})",
        "",
    ]
    if multi:
        header.append("RECORDS")
        header += [f"  {ids[r]:<{id_width}}  {lengths[r]:>12,} bp" for r in range(min(len(records), max_rows))]
        if len(records) > max_rows:
            header.append(f"  ... ({len(records) - max_rows:,} more records)")
        header.append("")
    header += ["SUMMARY", *summary, ""]
    return "\n".join(header + overlaps + details), lanes


def gel_pages(name, lanes, wells=GEL_WELLS):
    """Spread the sample lanes over as many gels as needed.

    Returns [(title, lanes, number of its first lane), ...]; every gel also
    gets its own marker lane.
    """
    per_gel = wells - 1
    chunks = [lanes[i:i + per_gel] for i in range(0, len(lanes), per_gel)]
    return [(name if len(chunks) == 1 else f"Gel {i + 1} of {len(chunks)}: {name}", chunk, 1 + i * per_gel)
            for i, chunk in enumerate(chunks)]


def simulate_gel(lanes, title="", ladder=LADDER, fig=None, first_lane=1):
    """Draw an agarose gel. `lanes` is a list of (label, fragment sizes in bp)."""
    lanes = [("Marker", ladder), *lanes]
    # Long labels (enzyme combinations) don't fit above a lane: number the lanes instead
    numbered = max(len(label) for label, _ in lanes) > 8
    height, lane_w, gap, well_y = 600, 40, 14, 24
    width = gap + len(lanes) * (lane_w + gap)

    def migration(bp):
        # Distance travelled is roughly linear in log10(size) within the resolving range
        bp = np.clip(np.asarray(bp, float), GEL_MIN_BP, GEL_MAX_BP)
        frac = np.log10(GEL_MAX_BP / bp) / np.log10(GEL_MAX_BP / GEL_MIN_BP)
        return well_y + 4 + frac * (height - well_y - 14)

    k = np.arange(-8, 9)
    band_shape = np.exp(-k ** 2 / (2 * 2.2 ** 2))
    lane_edges = np.minimum(1, np.minimum(np.arange(lane_w) + 1, lane_w - np.arange(lane_w)) / 4)

    profiles = []
    for i, (_, sizes) in enumerate(lanes):
        sizes = np.asarray(sizes, float)
        # Same amount of DNA in every digest lane; a band's stain is proportional
        # to its mass, i.e. to its length. The ladder has equal mass per band.
        mass = np.full_like(sizes, 1 / len(sizes)) if i == 0 else sizes / sizes.sum()
        on_gel = sizes >= GEL_MIN_BP
        profile = np.zeros(height)
        np.add.at(profile, migration(sizes[on_gel]).astype(int), mass[on_gel])
        profiles.append(np.convolve(profile, band_shape, mode="same"))
    # Scale the sample lanes to a high percentile rather than their single brightest
    # spot, so the smear of a digested genome stays visible next to sharp bands
    samples = np.concatenate(profiles[1:])
    reference = np.percentile(samples[samples > 0], 99) if (samples > 0).any() else 1
    img = np.full((height, width), 0.05)  # faint background glow of the gel
    for i, profile in enumerate(profiles):
        x0 = gap + i * (lane_w + gap)
        brightness = np.clip(profile / (profile.max() if i == 0 else reference), 0, 1) ** 0.45
        img[:, x0:x0 + lane_w] += 0.95 * brightness[:, None] * lane_edges

    if fig is None:
        fig = Figure(figsize=(max(5, 0.85 * len(lanes) + 2) + (3 if numbered else 0), 7))
    fig.clear()
    fig.set_facecolor("#161616")
    ax = fig.add_subplot()
    ax.imshow(img, cmap="gray", vmin=0, vmax=1, aspect="auto", interpolation="bilinear")
    for i in range(len(lanes)):
        x0 = gap + i * (lane_w + gap)
        ax.add_patch(Rectangle((x0 - 0.5, well_y - 14), lane_w, 10, facecolor="#050505", edgecolor="#808080"))

    ax.xaxis.tick_top()
    ax.set_xticks([gap + i * (lane_w + gap) + lane_w / 2 for i in range(len(lanes))])
    if numbered:
        ax.set_xticklabels(["M", *(str(first_lane + i) for i in range(len(lanes) - 1))])
        key = ["M   Marker", *(f"{first_lane + i:<3} {label}" for i, (label, _) in enumerate(lanes[1:]))]
    else:
        ax.set_xticklabels([label for label, _ in lanes])
    ax.set_yticks(migration(ladder))
    ax.set_yticklabels([f"{s / 1000:g} kb" if s >= 1000 else f"{s} bp" for s in ladder])
    ax.tick_params(colors="#dddddd", labelsize=9)
    for spine in ax.spines.values():
        spine.set_color("#444444")
    if title:
        ax.set_title(title if len(title) <= 70 else title[:67] + "...", color="white", fontsize=10, pad=40)
    fig.text(0.5, 0.01, f"Simulated agarose gel - fragments < {GEL_MIN_BP} bp run off, "
             f"> {GEL_MAX_BP // 1000} kb stay near the wells", ha="center", color="#999999", fontsize=8)
    inch = 1 / fig.get_figwidth()  # margins in inches, whatever the figure size
    right = 1 - (2.9 if numbered else 0.2) * inch
    fig.subplots_adjust(left=0.9 * inch, right=right, top=0.86, bottom=0.05)
    if numbered:
        fig.text(right + 0.25 * inch, 0.86, "\n".join(key), va="top", family="monospace",
                 color="#dddddd", fontsize=8.5, linespacing=1.6)
    return fig


def run_gui():
    import tkinter as tk
    from tkinter import filedialog, messagebox, ttk
    from tkinter.scrolledtext import ScrolledText

    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

    class App:
        def __init__(self, root):
            self.root = root
            self.seq_name, self.records = None, []
            self.enzymes = {name: Enzyme.parse(name, site) for name, site in ENZYMES.items()}
            self.checked = {}
            root.title("Restriction digest & gel electrophoresis simulator")
            root.geometry("1250x800")
            ttk.Style().configure("Mono.TCheckbutton", font="TkFixedFont")

            # 1. DNA to be digested
            src = ttk.LabelFrame(root, text="1. DNA to be digested", padding=8)
            src.pack(fill="x", padx=8, pady=(8, 4))
            ttk.Label(src, text="NCBI accession:").grid(row=0, column=0, sticky="w")
            self.accession = tk.StringVar(value="NC_001416")
            ttk.Entry(src, textvariable=self.accession, width=16).grid(row=0, column=1, padx=4)
            ttk.Button(src, text="Fetch from NCBI", command=self.fetch).grid(row=0, column=2)
            ttk.Button(src, text="Open FASTA...", command=self.open_fasta).grid(row=0, column=3, padx=4)
            ttk.Button(src, text="Use pasted sequence", command=self.use_pasted).grid(row=0, column=4)
            self.circular = tk.BooleanVar()
            ttk.Checkbutton(src, text="Circular DNA (plasmid / most bacterial genomes)",
                            variable=self.circular).grid(row=0, column=5, padx=12, sticky="w")
            self.paste = tk.Text(src, height=3, wrap="char", font="TkFixedFont")
            self.paste.grid(row=1, column=0, columnspan=6, sticky="ew", pady=4)
            src.columnconfigure(5, weight=1)
            self.status = tk.StringVar(
                value="No sequence loaded. Fetch NC_001416 (phage lambda, 48.5 kb), open a FASTA file, "
                      "or paste a sequence above.")
            ttk.Label(src, textvariable=self.status, foreground="#1f4e79").grid(
                row=2, column=0, columnspan=6, sticky="w")

            body = ttk.Frame(root)
            body.pack(fill="both", expand=True, padx=8, pady=(4, 8))

            # 2. Restriction enzymes
            enz = ttk.LabelFrame(body, text="2. Restriction enzymes", padding=8)
            enz.pack(side="left", fill="y")
            self.enzyme_list = ttk.Frame(enz)
            self.enzyme_list.pack(fill="x")
            for name in self.enzymes:
                self.add_checkbox(name, checked=name in DEFAULT_ENZYMES)
            ttk.Separator(enz).pack(fill="x", pady=8)
            ttk.Label(enz, text="Add an enzyme (mark the cut with ^):").pack(anchor="w")
            row = ttk.Frame(enz)
            row.pack(fill="x", pady=2)
            self.new_name, self.new_site = tk.StringVar(), tk.StringVar()
            ttk.Entry(row, textvariable=self.new_name, width=9).pack(side="left")
            ttk.Entry(row, textvariable=self.new_site, width=12).pack(side="left", padx=4)
            ttk.Button(row, text="Add", width=5, command=self.add_enzyme).pack(side="left")
            ttk.Label(enz, text="e.g.  EcoRV   GAT^ATC", foreground="gray").pack(anchor="w")
            ttk.Separator(enz).pack(fill="x", pady=8)
            ttk.Label(enz, text="Enzyme combinations:").pack(anchor="w")
            self.combine = tk.StringVar(value=COMBINE_MODES["all"])
            ttk.Combobox(enz, textvariable=self.combine, values=list(COMBINE_MODES.values()),
                         state="readonly", width=32).pack(fill="x", pady=2)
            ttk.Button(enz, text="3. Digest & run gel", command=self.run).pack(fill="x", pady=(12, 0))

            # Results and gel
            self.tabs = ttk.Notebook(body)
            self.tabs.pack(side="left", fill="both", expand=True, padx=(8, 0))
            self.report = ScrolledText(self.tabs, font="TkFixedFont", wrap="none")
            self.tabs.add(self.report, text="Results")
            gel_tab = ttk.Frame(self.tabs)
            self.tabs.add(gel_tab, text="Gel")
            bar = ttk.Frame(gel_tab)
            bar.pack(side="top", fill="x")
            ttk.Label(bar, text="Show:").pack(side="left", padx=(4, 0))
            self.gel_choice = ttk.Combobox(bar, state="readonly", width=30)
            self.gel_choice.pack(side="left", padx=4, pady=3)
            self.gel_choice.bind("<<ComboboxSelected>>", lambda _: self.show_gel(self.gel_choice.current()))
            self.pages = []
            self.fig = Figure(figsize=(7, 6))
            self.canvas = FigureCanvasTkAgg(self.fig, master=gel_tab)
            toolbar = NavigationToolbar2Tk(self.canvas, gel_tab, pack_toolbar=False)  # has a Save button
            toolbar.pack(side="bottom", fill="x")
            self.canvas.get_tk_widget().pack(side="top", fill="both", expand=True)

        def add_checkbox(self, name, checked=False):
            var = tk.BooleanVar(value=checked)
            ttk.Checkbutton(self.enzyme_list, text=f"{name:<9}{self.enzymes[name].notation}",
                            variable=var, style="Mono.TCheckbutton").pack(anchor="w")
            self.checked[name] = var

        def add_enzyme(self):
            name = self.new_name.get().strip()
            try:
                if name in self.enzymes:
                    raise ValueError(f"{name} is already in the list.")
                self.enzymes[name] = Enzyme.parse(name, self.new_site.get())
            except ValueError as err:
                messagebox.showerror("Add enzyme", str(err))
                return
            self.add_checkbox(name, checked=True)
            self.new_name.set("")
            self.new_site.set("")

        def set_records(self, records, source):
            self.seq_name, self.records = describe(records, source), records
            total = sum(len(seq) for _, seq in records)
            self.status.set(f"Loaded: {self.seq_name}  ({total:,} bp)")

        def fetch(self):
            accession = self.accession.get().strip()
            if not accession:
                return
            self.status.set(f"Fetching {accession} from NCBI...")

            def work():
                try:
                    records = fetch_ncbi(accession)
                except Exception as err:
                    message = f"Could not fetch {accession}: {err}"
                    self.root.after(0, lambda: (self.status.set(message),
                                                messagebox.showerror("NCBI", message)))
                else:
                    self.root.after(0, self.set_records, records, accession)

            threading.Thread(target=work, daemon=True).start()

        def open_fasta(self):
            path = filedialog.askopenfilename(
                filetypes=[("FASTA", "*.fasta *.fa *.fna *.fas *.txt"), ("All files", "*")])
            if path:
                self.load_text(Path(path).read_text(), Path(path).name)

        def use_pasted(self):
            self.load_text(self.paste.get("1.0", "end"), "pasted sequence")

        def load_text(self, text, default_name):
            try:
                self.set_records(parse_fasta(text, default_name), default_name)
            except ValueError as err:
                messagebox.showerror("Sequence", str(err))

        def run(self):
            if not self.records:
                messagebox.showinfo("Digest", "Load a DNA sequence first.")
                return
            chosen = [self.enzymes[name] for name, var in self.checked.items() if var.get()]
            if not chosen:
                messagebox.showinfo("Digest", "Select at least one restriction enzyme.")
                return
            mode = next(key for key, label in COMBINE_MODES.items() if label == self.combine.get())
            text, lanes = analyse(self.seq_name, self.records, chosen, self.circular.get(), mode)
            self.report.delete("1.0", "end")
            self.report.insert("1.0", text)
            self.pages = gel_pages(self.seq_name, lanes)
            self.gel_choice["values"] = [
                f"Gel {i} of {len(self.pages)}  (lanes {first}-{first + len(chunk) - 1})"
                for i, (_, chunk, first) in enumerate(self.pages, 1)]
            self.gel_choice.current(0)
            self.show_gel(0)
            self.tabs.select(1)

        def show_gel(self, index):
            title, chunk, first = self.pages[index]
            simulate_gel(chunk, title=title, fig=self.fig, first_lane=first)
            self.canvas.draw_idle()

    root = tk.Tk()
    App(root)
    root.mainloop()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--accession", help="NCBI nucleotide accession, e.g. NC_001416 (phage lambda)")
    source.add_argument("--fasta", type=Path, help="FASTA file with the DNA to digest")
    parser.add_argument("-e", "--enzymes", nargs="+", default=DEFAULT_ENZYMES,
                        help=f"enzymes to use, from: {', '.join(ENZYMES)} (default: %(default)s)")
    parser.add_argument("--custom", nargs="+", default=[], metavar="NAME=SITE",
                        help="extra enzymes with the cut marked by ^, e.g. EcoRV=GAT^ATC")
    parser.add_argument("--combine", choices=COMBINE_MODES, default="all",
                        help="enzyme combinations to digest with as well: "
                             + "; ".join(f"{key} = {text.lower()}" for key, text in COMBINE_MODES.items())
                             + " (default: %(default)s)")
    parser.add_argument("--circular", action="store_true", help="treat the DNA as circular")
    parser.add_argument("--gel", type=Path,
                        help="save the simulated gel image (png, pdf or svg); "
                             "when the lanes need several gels they are saved as NAME_1, NAME_2, ...")
    parser.add_argument("--max-rows", type=int, default=100,
                        help="max positions/fragments listed per enzyme (default: %(default)s)")
    args = parser.parse_args(argv)

    if not (args.accession or args.fasta):
        run_gui()
        return

    known = {name.lower(): name for name in ENZYMES}
    enzymes = []
    for name in args.enzymes:
        if name.lower() not in known:
            parser.error(f"unknown enzyme '{name}' (known: {', '.join(ENZYMES)}; use --custom for others)")
        enzymes.append(Enzyme.parse(known[name.lower()], ENZYMES[known[name.lower()]]))
    for spec in args.custom:
        name, _, notation = spec.partition("=")
        try:
            enzymes.append(Enzyme.parse(name, notation))
        except ValueError as err:
            parser.error(str(err))

    if args.accession:
        records, source = fetch_ncbi(args.accession), args.accession
    else:
        records, source = parse_fasta(args.fasta.read_text(), args.fasta.name), args.fasta.name
    name = describe(records, source)

    text, lanes = analyse(name, records, enzymes, args.circular, args.combine, max_rows=args.max_rows)
    print(text)
    if args.gel:
        pages = gel_pages(name, lanes)
        for i, (title, chunk, first) in enumerate(pages, 1):
            path = args.gel if len(pages) == 1 else args.gel.with_name(f"{args.gel.stem}_{i}{args.gel.suffix}")
            fig = simulate_gel(chunk, title=title, first_lane=first)
            fig.savefig(path, dpi=150, facecolor=fig.get_facecolor())
            print(f"Gel image saved to {path}")


if __name__ == "__main__":
    main()
