#!/usr/bin/env python3
"""Transposon simulator: a random DNA sequence with inserted inverted repeats.

A (simplified) transposon is a stretch of DNA flanked by inverted repeats (IRs):

    5'-[ IR ]------- interior (>= 10 bp) -------[ reverse complement of IR ]-3'

Two transposons are inserted into a random sequence for each case:
    normal       one after the other
    nested       one inside the interior of the other (engulfed)
    overlapping  the second starts inside the first and ends after it

The sequence is then searched for every pair of inverted repeats, without
using what was inserted; each pair found is reported as a transposon with its
position and length, and compared with what was inserted.

    python transposons.py
    python transposons.py --length 5000 --seed 7 --plot transposons.png --fasta transposons.fasta
"""

import argparse
import itertools
import random
import textwrap
from collections import defaultdict
from dataclasses import dataclass

COMPLEMENT = str.maketrans("ACGT", "TGCA")
PAIR = {"A": "T", "C": "G", "G": "C", "T": "A"}
CASES = ("normal", "nested", "overlapping")
CASE_COLORS = {"normal": "#2a78d6", "nested": "#eb6834", "overlapping": "#1baf7a"}


def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


@dataclass
class Transposon:
    start: int  # 0-based index of the first base of the left IR
    end: int    # 0-based index one past the last base of the right IR
    ir: int     # length of each inverted repeat
    case: str = ""
    name: str = ""

    @property
    def length(self):
        return self.end - self.start

    @property
    def spacing(self):
        """Distance between the two inverted repeats (the interior)."""
        return self.length - 2 * self.ir

    def coords(self):
        """1-based inclusive (start, end, left IR end, right IR start)."""
        return self.start + 1, self.end, self.start + self.ir, self.end - self.ir + 1


def layout(case, rng, ir_range, min_gap):
    """Two transposons arranged as `case`, at positions relative to 0.

    Returns (size of the block, [transposons]).
    """
    k1, k2 = rng.randint(*ir_range), rng.randint(*ir_range)
    if case == "normal":
        first = Transposon(0, 2 * k1 + rng.randint(min_gap, 250), k1)
        start = first.end + rng.randint(0, 30)
        second = Transposon(start, start + 2 * k2 + rng.randint(min_gap, 250), k2)
        return second.end, [first, second]
    if case == "nested":
        before = k1 + rng.randint(min_gap, 80)
        inner = Transposon(before, before + 2 * k2 + rng.randint(min_gap, 150), k2)
        outer = Transposon(0, inner.end + rng.randint(min_gap, 80) + k1, k1)
        return outer.end, [outer, inner]
    # overlapping:  IR1 -g1- IR2 -g2- IR1' -g3- IR2'
    g1, g2, g3 = (rng.randint(min_gap, 120) for _ in range(3))
    first = Transposon(0, k1 + g1 + k2 + g2 + k1, k1)
    second = Transposon(k1 + g1, first.end + g3 + k2, k2)
    return second.end, [first, second]


def simulate(length, rng, ir_range=(15, 25), min_gap=10, margin=20):
    """Random sequence of `length` bp with two transposons inserted for each case."""
    blocks = [(case, *layout(case, rng, ir_range, min_gap)) for case in CASES]
    free = length - sum(size for _, size, _ in blocks) - margin * (len(blocks) + 1)
    if free < 0:
        raise ValueError(f"--length is too short for these transposons; use at least {length - free} bp")
    points = sorted(rng.randint(0, free) for _ in blocks)  # random spacing between the blocks
    seq = [rng.choice("ACGT") for _ in range(length)]
    inserted, protected, pos, previous = [], set(), 0, 0
    for (case, size, members), point in zip(blocks, points):
        pos += margin + point - previous
        previous = point
        for t in members:
            t.start, t.end, t.case = t.start + pos, t.end + pos, case
            ir = "".join(rng.choice("ACGT") for _ in range(t.ir))
            seq[t.start:t.start + t.ir] = ir
            seq[t.end - t.ir:t.end] = reverse_complement(ir)
            protected.update(range(t.start, t.start + t.ir), range(t.end - t.ir, t.end))
            inserted.append(t)
        pos += size
    _keep_irs_exact(seq, inserted, protected, rng)
    _remove_chance_repeats(seq, inserted, protected, rng, ir_range[0], min_gap)
    inserted.sort(key=lambda t: (t.start, -t.end))
    for i, t in enumerate(inserted, 1):
        t.name = f"T{i}"
    return "".join(seq), inserted


def _keep_irs_exact(seq, transposons, protected, rng):
    """Change background bases that would by chance lengthen an inserted IR pair.

    If the bases just outside (or just inside) the two IRs happen to pair as
    well, the repeat really is longer than the one inserted, and any search
    would report different boundaries.
    """
    for _ in range(50):
        changed = False
        for t in transposons:
            a, b, c, d = t.start, t.start + t.ir, t.end - t.ir, t.end
            for p, q in ((a - 1, d), (b, c - 1)):  # just outside, just inside
                if p < 0 or q >= len(seq) or seq[p] != PAIR[seq[q]]:
                    continue
                if p not in protected:
                    seq[p] = rng.choice([x for x in "ACGT" if x != PAIR[seq[q]]])
                elif q not in protected:
                    seq[q] = rng.choice([x for x in "ACGT" if x != PAIR[seq[p]]])
                else:
                    raise RuntimeError("two inverted repeats touch; try another --seed")
                changed = True
        if not changed:
            return
    raise RuntimeError("could not keep the inverted repeats exact; try another --seed")


def _remove_chance_repeats(seq, inserted, protected, rng, min_ir, min_gap):
    """Break up inverted repeats that the random background contains by chance.

    About 1 in 500 random 3 kb sequences holds a 15 bp inverted repeat pair on
    its own; changing one of its background bases leaves only the inserted ones.
    """
    wanted = {(t.start, t.end, t.ir) for t in inserted}
    for _ in range(50):
        chance = [t for t in find_transposons("".join(seq), min_ir, min_gap)
                  if (t.start, t.end, t.ir) not in wanted]
        if not chance:
            return
        for t in chance:
            free = [p for p in itertools.chain(range(t.start, t.start + t.ir), range(t.end - t.ir, t.end))
                    if p not in protected]
            if not free:
                raise RuntimeError("inserted inverted repeats pair up by chance; try another --seed")
            p = rng.choice(free)
            seq[p] = rng.choice([x for x in "ACGT" if x != seq[p]])
        _keep_irs_exact(seq, inserted, protected, rng)
    raise RuntimeError("could not remove chance inverted repeats; try another --seed")


def find_transposons(seq, min_ir=15, min_gap=10):
    """Every pair of inverted repeats (>= min_ir bp, >= min_gap bp apart).

    Each k-mer is compared with the reverse complements of all later k-mers,
    so nested and overlapping elements are found as well as separate ones.
    Each match is extended to the longest inverted repeat it belongs to.
    """
    n, k = len(seq), min_ir
    where = defaultdict(list)
    for i in range(n - k + 1):
        where[seq[i:i + k]].append(i)
    found = set()
    for i in range(n - k + 1):
        for j in where.get(reverse_complement(seq[i:i + k]), ()):
            if j < i + k + min_gap:
                continue
            a, b, c, d = i, i + k, j, j + k  # left IR [a, b), right IR [c, d)
            while a > 0 and d < n and seq[a - 1] == PAIR.get(seq[d]):
                a, d = a - 1, d + 1
            while c - b - 2 >= min_gap and seq[b] == PAIR.get(seq[c - 1]):
                b, c = b + 1, c - 1
            found.add((a, d, b - a))
    return [Transposon(start, end, ir) for start, end, ir in sorted(found, key=lambda f: (f[0], -f[1]))]


def relations(transposons):
    """How each transposon sits relative to the others, by name."""
    notes = {t.name: [] for t in transposons}
    for x, y in itertools.combinations(sorted(transposons, key=lambda t: (t.start, -t.end)), 2):
        if y.start >= x.end:
            continue
        if y.end <= x.end:
            notes[x.name].append(f"contains {y.name}")
            notes[y.name].append(f"nested in {x.name}")
        else:
            overlap = x.end - y.start
            notes[x.name].append(f"overlaps {y.name} by {overlap} bp")
            notes[y.name].append(f"overlaps {x.name} by {overlap} bp")
    return {name: "; ".join(parts) or "separate" for name, parts in notes.items()}


def _table(transposons, extra_title=None, extra=None):
    related = relations(transposons)
    head = (f"{'Name':<6}{'Start':>7}{'End':>7}{'Length':>8}   {'Left IR':<13}{'Right IR':<13}"
            f"{'IR':>3}{'Spacing':>9}   {'Relation':<28}" + (extra_title or ""))
    rows = [head, "-" * len(head)]
    for t in transposons:
        start, end, left_end, right_start = t.coords()
        rows.append(f"{t.name:<6}{start:>7,}{end:>7,}{t.length:>8,}   "
                    f"{f'{start:,}-{left_end:,}':<13}{f'{right_start:,}-{end:,}':<13}"
                    f"{t.ir:>3}{t.spacing:>9,}   {related[t.name]:<28}" + (extra(t) if extra else ""))
    return rows


def report(seq, inserted, found, seed, min_ir, min_gap):
    gc = (seq.count("G") + seq.count("C")) / len(seq)
    lines = [
        f"Random DNA sequence: {len(seq):,} bp (seed {seed}, GC {gc:.1%})",
        f"Transposon model   : 5'-[IR]--interior (>= {min_gap} bp)--[reverse complement of IR]-3'",
        "Positions are 1-based and inclusive; Spacing = distance between the two IRs.",
        "",
        "INSERTED TRANSPOSONS",
        *_table(inserted, "Case", lambda t: t.case),
        "",
        "Inverted repeats (the right IR is the reverse complement of the left one):",
    ]
    for t in inserted:
        lines.append(f"  {t.name:<4} 5'-{seq[t.start:t.start + t.ir]}-3'  ...  5'-{seq[t.end - t.ir:t.end]}-3'")

    # Name what the search found after the inserted transposon it matches, if any
    by_position = {(t.start, t.end, t.ir): t for t in inserted}
    extra = 0
    for t in found:
        match = by_position.get((t.start, t.end, t.ir))
        if match:
            t.name, t.case = match.name, match.case
        else:
            extra += 1
            t.name = f"X{extra}"
    lines += [
        "",
        f"FOUND BY SEARCHING THE SEQUENCE FOR INVERTED REPEATS (>= {min_ir} bp, >= {min_gap} bp apart)",
        *_table(found, "Case (if inserted)", lambda t: t.case or "not inserted"),
        "",
    ]
    missed = [t.name for t in inserted if (t.start, t.end, t.ir) not in {(f.start, f.end, f.ir) for f in found}]
    if not missed and not extra:
        lines.append(f"Result: all {len(inserted)} inserted transposons were found at their exact positions, "
                     "and no other inverted repeats.")
    else:
        if missed:
            lines.append(f"Result: not found: {', '.join(missed)}")
        if extra:
            lines.append(f"Result: {extra} inverted repeat pair(s) that were not inserted (X...) - random "
                         "matches; raise the minimum IR length to avoid them")
    return "\n".join(lines)


def plot_map(seq_len, transposons, path, title):
    """Draw the transposons along the sequence; nested/overlapping ones stack upwards."""
    from matplotlib.figure import Figure
    from matplotlib.patches import Patch, Polygon

    width_in = 12
    bp_per_char = seq_len / (width_in * 72 * 0.9 / 4.9)  # ~4.9 pt per character at 8 pt
    labels = {t.name: f"{t.name}  {t.start + 1:,}-{t.end:,}  ({t.length:,} bp)" for t in transposons}
    rows, row_ends = {}, []
    for t in sorted(transposons, key=lambda t: (t.start, -t.end)):
        half = len(labels[t.name]) * bp_per_char / 2
        lo, hi = min(t.start, (t.start + t.end) / 2 - half), max(t.end, (t.start + t.end) / 2 + half)
        row = next((r for r, last in enumerate(row_ends) if lo > last), len(row_ends))
        if row == len(row_ends):
            row_ends.append(hi)
        row_ends[row] = hi
        rows[t.name] = row

    fig = Figure(figsize=(width_in, 1.8 + 0.75 * len(row_ends)))
    fig.set_facecolor("#fcfcfb")
    ax = fig.add_subplot()
    ax.set_facecolor("#fcfcfb")
    ax.plot([0, seq_len], [-0.7, -0.7], color="#a9a8a2", lw=4, solid_capstyle="butt")
    arrow = max(seq_len * 0.004, 1)
    for t in transposons:
        y, color = rows[t.name], CASE_COLORS.get(t.case, "#6b6a64")
        ax.plot([t.start, t.end], [y, y], color=color, lw=2)
        w = max(t.ir, arrow)
        # IRs as arrowheads pointing at each other: ► ... ◄
        ax.add_patch(Polygon([(t.start, y - 0.2), (t.start, y + 0.2), (t.start + w, y)], color=color))
        ax.add_patch(Polygon([(t.end, y - 0.2), (t.end, y + 0.2), (t.end - w, y)], color=color))
        ax.text((t.start + t.end) / 2, y + 0.28, labels[t.name], ha="center", va="bottom",
                fontsize=8, color="#2b2a27")
    ax.set_xlim(0, seq_len)
    ax.set_ylim(-1.1, len(row_ends) + 0.1)
    ax.set_yticks([])
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#a9a8a2")
    ax.tick_params(colors="#55544f", labelsize=8)
    ax.set_xlabel("position in the sequence (bp)", fontsize=9, color="#55544f")
    ax.set_title(title, loc="left", fontsize=11, color="#2b2a27")
    ax.legend(handles=[Patch(color=c, label=label) for label, c in
                       (("normal (one after the other)", CASE_COLORS["normal"]),
                        ("nested", CASE_COLORS["nested"]),
                        ("overlapping", CASE_COLORS["overlapping"]))],
              loc="lower right", bbox_to_anchor=(1, 1.02), ncol=3, frameon=False, fontsize=8)
    fig.subplots_adjust(left=0.03, right=0.98, top=1 - 0.75 / fig.get_figheight(),
                        bottom=0.75 / fig.get_figheight())
    fig.savefig(path, dpi=150, facecolor=fig.get_facecolor())


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--length", type=int, default=3000, help="length of the random sequence (default: %(default)s)")
    parser.add_argument("--seed", type=int, default=1, help="random seed; change it for another sequence (default: %(default)s)")
    parser.add_argument("--ir", type=int, nargs=2, default=[15, 25], metavar=("MIN", "MAX"),
                        help="length range of the inverted repeats (default: 15 25)")
    parser.add_argument("--min-gap", type=int, default=10,
                        help="minimum distance between the two IRs of a transposon (default: %(default)s)")
    parser.add_argument("--fasta", help="save the generated sequence as FASTA")
    parser.add_argument("--plot", help="save a map of the transposons (png, pdf or svg)")
    args = parser.parse_args(argv)
    if not 1 <= args.ir[0] <= args.ir[1]:
        parser.error("--ir needs 1 <= MIN <= MAX")

    rng = random.Random(args.seed)
    try:
        seq, inserted = simulate(args.length, rng, tuple(args.ir), args.min_gap)
    except (ValueError, RuntimeError) as err:
        parser.error(str(err))
    found = find_transposons(seq, min_ir=args.ir[0], min_gap=args.min_gap)
    print(report(seq, inserted, found, args.seed, args.ir[0], args.min_gap))

    if args.fasta:
        with open(args.fasta, "w") as f:
            f.write(f">random_dna_with_transposons seed={args.seed} length={len(seq)}\n")
            f.write("\n".join(textwrap.wrap(seq, 70)) + "\n")
        print(f"\nSequence saved to {args.fasta}")
    if args.plot:
        plot_map(len(seq), found, args.plot, f"Transposons found in a random {len(seq):,} bp sequence")
        print(f"Map saved to {args.plot}")


if __name__ == "__main__":
    main()
