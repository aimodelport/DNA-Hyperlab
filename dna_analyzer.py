"""Simple CLI DNA analyzer using Biopython for translation."""

from collections import Counter
from math import log2

from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction
from Bio.SeqUtils.ProtParam import ProteinAnalysis

from dna_3d_model import plot_dna_helix

VALID_BASES = {"A", "T", "C", "G"}
START_CODON = "ATG"
STOP_CODONS = {"TAA", "TAG", "TGA"}
DNA_COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
MOTIFS = {
    "TATA_box_like": "TATAAA",
    "Kozak_like_ATG_context": "GCCACCATG",
    "PolyA_signal": "AATAAA",
    "CpG_dinucleotide": "CG",
}
RESTRICTION_SITES = {
    "EcoRI": "GAATTC",
    "BamHI": "GGATCC",
    "HindIII": "AAGCTT",
    "NotI": "GCGGCCGC",
    "XhoI": "CTCGAG",
}


def clean_sequence(sequence: str) -> str:
    """Normalize user input by stripping spaces/newlines and uppercasing."""
    return "".join(sequence.split()).upper()


def validate_dna(sequence: str) -> tuple[bool, set[str]]:
    """Return (is_valid, invalid_characters)."""
    invalid = {base for base in sequence if base not in VALID_BASES}
    return len(sequence) > 0 and not invalid, invalid


def gc_content(sequence: str) -> float:
    """Return GC percentage for a non-empty DNA sequence."""
    return gc_fraction(sequence) * 100


def get_codons(sequence: str, include_incomplete: bool = False) -> list[str]:
    """Split sequence into codons (triplets)."""
    codons = [sequence[i : i + 3] for i in range(0, len(sequence), 3)]
    if include_incomplete:
        return codons
    return [codon for codon in codons if len(codon) == 3]


def find_codons(sequence: str) -> tuple[list[int], list[int]]:
    """Find start and stop codons by scanning every position."""
    start_positions = []
    stop_positions = []

    for i in range(len(sequence) - 2):
        codon = sequence[i : i + 3]
        if codon == START_CODON:
            start_positions.append(i)
        elif codon in STOP_CODONS:
            stop_positions.append(i)

    return start_positions, stop_positions


def reverse_complement(sequence: str) -> str:
    """Return reverse complement for a DNA sequence."""
    return "".join(DNA_COMPLEMENT[base] for base in reversed(sequence))


def compare_sequences(seq1: str, seq2: str) -> tuple[list[tuple[int, str, str]], str]:
    """Compare two sequences and report base differences.

    Returns:
        mutations: list of (position, base_in_seq1, base_in_seq2), 0-based index
        note: extra information when lengths differ
    """
    length = min(len(seq1), len(seq2))
    mutations = []

    for i in range(length):
        if seq1[i] != seq2[i]:
            mutations.append((i, seq1[i], seq2[i]))

    note = ""
    if len(seq1) != len(seq2):
        note = (
            f"Sequences have different lengths "
            f"({len(seq1)} vs {len(seq2)}); compared first {length} bases."
        )

    return mutations, note


def translate_dna(sequence: str) -> str:
    """Translate DNA to protein sequence with Biopython."""
    full_codons = (len(sequence) // 3) * 3
    coding_region = sequence[:full_codons]
    return str(Seq(coding_region).translate())


def six_frame_translations(sequence: str) -> dict[str, str]:
    """Return 6-frame translation map (3 forward, 3 reverse)."""
    seq = Seq(sequence)
    rev = seq.reverse_complement()

    frames: dict[str, str] = {}
    for frame in range(3):
        forward_region = str(seq[frame : len(seq) - ((len(seq) - frame) % 3)])
        reverse_region = str(rev[frame : len(rev) - ((len(rev) - frame) % 3)])
        frames[f"+{frame + 1}"] = str(Seq(forward_region).translate()) if forward_region else ""
        frames[f"-{frame + 1}"] = str(Seq(reverse_region).translate()) if reverse_region else ""
    return frames


def find_orfs_in_protein(
    protein: str, frame_label: str, min_length_aa: int = 30
) -> list[dict[str, int | str]]:
    """Find ORFs in protein string using M...* rule."""
    orfs: list[dict[str, int | str]] = []
    n = len(protein)
    i = 0
    while i < n:
        if protein[i] == "M":
            j = i + 1
            while j < n and protein[j] != "*":
                j += 1
            if j < n:
                aa_length = j - i
                if aa_length >= min_length_aa:
                    orfs.append(
                        {
                            "frame": frame_label,
                            "aa_start": i,
                            "aa_stop": j,
                            "aa_length": aa_length,
                            "protein": protein[i:j],
                        }
                    )
                i = j + 1
                continue
        i += 1
    return orfs


def find_orfs_six_frames(sequence: str, min_length_aa: int = 30) -> list[dict[str, int | str]]:
    """Find ORFs across all six translated frames."""
    all_orfs: list[dict[str, int | str]] = []
    frame_map = six_frame_translations(sequence)
    for frame, protein in frame_map.items():
        all_orfs.extend(find_orfs_in_protein(protein, frame, min_length_aa=min_length_aa))
    return sorted(all_orfs, key=lambda x: int(x["aa_length"]), reverse=True)


def codon_usage(sequence: str) -> dict[str, int]:
    """Count codon frequencies for full triplets only."""
    usage: dict[str, int] = {}
    for codon in get_codons(sequence):
        usage[codon] = usage.get(codon, 0) + 1
    return dict(sorted(usage.items(), key=lambda kv: (-kv[1], kv[0])))


def analyze_protein_properties(protein: str) -> dict[str, object]:
    """Return amino acid profile and physicochemical metrics."""
    cleaned = protein.replace("*", "")
    if not cleaned:
        return {"message": "No amino acids to analyze after removing stop codons."}

    analysis = ProteinAnalysis(cleaned)
    aa_percent = analysis.amino_acids_percent
    top_amino = sorted(aa_percent.items(), key=lambda kv: kv[1], reverse=True)[:10]

    return {
        "aa_length": len(cleaned),
        "molecular_weight": analysis.molecular_weight(),
        "aromaticity": analysis.aromaticity(),
        "instability_index": analysis.instability_index(),
        "isoelectric_point": analysis.isoelectric_point(),
        "gravy": analysis.gravy(),
        "top_amino_acids": top_amino,
        "extinction_coefficients": analysis.molar_extinction_coefficient(),
    }


def nucleotide_composition(sequence: str) -> dict[str, float]:
    """Return nucleotide percentages."""
    counts = Counter(sequence)
    n = len(sequence)
    return {base: (counts.get(base, 0) / n) * 100 for base in sorted(VALID_BASES)}


def shannon_entropy(sequence: str) -> float:
    """Shannon entropy in bits/base for A/T/C/G."""
    counts = Counter(sequence)
    n = len(sequence)
    entropy = 0.0
    for base in VALID_BASES:
        p = counts.get(base, 0) / n
        if p > 0:
            entropy -= p * log2(p)
    return entropy


def kmer_frequency(sequence: str, k: int) -> dict[str, int]:
    """Frequency of all k-mers in sequence."""
    if k <= 0 or k > len(sequence):
        return {}
    counts = Counter(sequence[i : i + k] for i in range(len(sequence) - k + 1))
    return dict(sorted(counts.items(), key=lambda kv: (-kv[1], kv[0])))


def motif_positions(sequence: str, motif: str) -> list[int]:
    """Return all overlapping motif start positions (0-based)."""
    positions = []
    m = len(motif)
    for i in range(len(sequence) - m + 1):
        if sequence[i : i + m] == motif:
            positions.append(i)
    return positions


def scan_named_patterns(sequence: str, patterns: dict[str, str]) -> dict[str, list[int]]:
    """Scan sequence for a set of named exact motifs."""
    hits: dict[str, list[int]] = {}
    for name, motif in patterns.items():
        pos = motif_positions(sequence, motif)
        if pos:
            hits[name] = pos
    return hits


def detect_tandem_repeats(
    sequence: str, unit_min: int = 2, unit_max: int = 6, min_repeats: int = 3
) -> list[dict[str, int | str]]:
    """Detect exact tandem repeats like CACACA or ATGATGATG."""
    repeats: list[dict[str, int | str]] = []
    n = len(sequence)
    for unit_len in range(unit_min, unit_max + 1):
        i = 0
        while i <= n - unit_len * min_repeats:
            unit = sequence[i : i + unit_len]
            rep = 1
            j = i + unit_len
            while j + unit_len <= n and sequence[j : j + unit_len] == unit:
                rep += 1
                j += unit_len
            if rep >= min_repeats:
                repeats.append(
                    {
                        "start": i,
                        "end": j - 1,
                        "unit": unit,
                        "unit_length": unit_len,
                        "repeats": rep,
                    }
                )
                i = j
            else:
                i += 1
    return repeats


def frame_to_nt_coordinates(frame_label: str, aa_start: int, aa_stop: int, dna_len: int) -> tuple[int, int]:
    """Convert ORF AA coordinates to nucleotide coordinates on original orientation."""
    frame = int(frame_label[1]) - 1
    if frame_label.startswith("+"):
        nt_start = frame + aa_start * 3
        nt_end = frame + aa_stop * 3 + 2
        return nt_start, nt_end

    # Reverse-strand coordinates mapped to original sequence indexing.
    rev_nt_start = frame + aa_start * 3
    rev_nt_end = frame + aa_stop * 3 + 2
    nt_start = dna_len - 1 - rev_nt_end
    nt_end = dna_len - 1 - rev_nt_start
    return nt_start, nt_end


def main() -> None:
    print("DNA Analyzer")
    print("-" * 40)

    raw_dna = input("Enter a DNA sequence: ")
    dna = clean_sequence(raw_dna)

    is_valid, invalid_chars = validate_dna(dna)
    if not is_valid:
        if not dna:
            print("Invalid DNA sequence: input is empty.")
        else:
            print(
                "Invalid DNA sequence. Only A, T, C, G are allowed. "
                f"Found: {', '.join(sorted(invalid_chars))}"
            )
        return

    print("\nValid DNA sequence.")
    print(f"Length: {len(dna)} bp")

    gc = gc_content(dna)
    print(f"\nGC Content: {gc:.2f}%")

    codons = get_codons(dna, include_incomplete=False)
    remainder = len(dna) % 3
    print("\nCodons (full triplets):")
    print(codons if codons else "No full codons.")
    if remainder:
        print(f"Note: Ignored {remainder} trailing base(s) not forming a full codon.")

    start, stop = find_codons(dna)
    print(f"\nStart Codons ({START_CODON}) at positions (0-based): {start}")
    print(f"Stop Codons ({', '.join(sorted(STOP_CODONS))}) at positions (0-based): {stop}")

    rev_comp = reverse_complement(dna)
    print("\nReverse Complement:")
    print(rev_comp)

    protein = translate_dna(dna)
    print("\nProtein Translation (from full codons only):")
    print(protein if protein else "No protein output (sequence shorter than 3 bases).")

    advanced = input(
        "\nRun advanced analysis (6 frames, ORFs, motif/restriction scan, k-mer stats, protein chemistry)? (y/n): "
    ).strip().lower()
    if advanced == "y":
        print("\nAdvanced Analysis")
        print("-" * 40)

        composition = nucleotide_composition(dna)
        entropy = shannon_entropy(dna)
        print("Nucleotide composition (%):", ", ".join(f"{b}:{v:.2f}" for b, v in composition.items()))
        print(f"Sequence complexity (Shannon entropy bits/base): {entropy:.4f} (max ~2.0000 for DNA)")

        frame_map = six_frame_translations(dna)
        print("Six-frame translations:")
        for frame_label, frame_protein in frame_map.items():
            preview = frame_protein[:80] + ("..." if len(frame_protein) > 80 else "")
            print(f"  Frame {frame_label}: {preview}")

        min_orf_str = input("Minimum ORF length in amino acids (default 30): ").strip()
        min_orf = int(min_orf_str) if min_orf_str.isdigit() else 30
        orfs = find_orfs_six_frames(dna, min_length_aa=min_orf)
        if orfs:
            print(f"\nTop ORFs found (min {min_orf} aa):")
            for idx, orf in enumerate(orfs[:10], start=1):
                nt_start, nt_end = frame_to_nt_coordinates(
                    str(orf["frame"]),
                    int(orf["aa_start"]),
                    int(orf["aa_stop"]),
                    len(dna),
                )
                print(
                    f"{idx}. Frame {orf['frame']} | AA {orf['aa_start']}->{orf['aa_stop']} "
                    f"| NT {nt_start}->{nt_end} | Length {orf['aa_length']}"
                )
                print(f"   Peptide: {orf['protein'][:70]}{'...' if len(str(orf['protein'])) > 70 else ''}")
        else:
            print(f"\nNo ORFs found with minimum length {min_orf} aa.")

        usage = codon_usage(dna)
        print("\nTop codon usage (up to 15 codons):")
        for codon, count in list(usage.items())[:15]:
            print(f"  {codon}: {count}")

        for k in (2, 3, 6):
            kfreq = kmer_frequency(dna, k)
            print(f"\nTop {k}-mer frequencies (up to 12):")
            for mer, count in list(kfreq.items())[:12]:
                print(f"  {mer}: {count}")

        motif_hits = scan_named_patterns(dna, MOTIFS)
        restriction_hits = scan_named_patterns(dna, RESTRICTION_SITES)
        print("\nMotif scan:")
        if motif_hits:
            for name, positions in motif_hits.items():
                print(f"  {name}: {positions[:20]}{'...' if len(positions) > 20 else ''}")
        else:
            print("  No configured motifs detected.")

        print("\nRestriction enzyme sites:")
        if restriction_hits:
            for enz, positions in restriction_hits.items():
                print(f"  {enz}: {positions[:20]}{'...' if len(positions) > 20 else ''}")
        else:
            print("  No configured restriction sites detected.")

        repeats = detect_tandem_repeats(dna, unit_min=2, unit_max=6, min_repeats=3)
        print("\nTandem repeats (top 10):")
        if repeats:
            repeats_sorted = sorted(
                repeats,
                key=lambda r: int(r["unit_length"]) * int(r["repeats"]),
                reverse=True,
            )
            for rep in repeats_sorted[:10]:
                print(
                    f"  start={rep['start']} end={rep['end']} unit={rep['unit']} "
                    f"(len={rep['unit_length']}) repeats={rep['repeats']}"
                )
        else:
            print("  No tandem repeats found with current thresholds.")

        protein_props = analyze_protein_properties(protein)
        if "message" in protein_props:
            print(f"\nProtein properties: {protein_props['message']}")
        else:
            print("\nProtein properties (main translation):")
            print(f"  Length (AA): {protein_props['aa_length']}")
            print(f"  Molecular weight: {protein_props['molecular_weight']:.2f}")
            print(f"  Aromaticity: {protein_props['aromaticity']:.4f}")
            print(f"  Instability index: {protein_props['instability_index']:.2f}")
            print(f"  Isoelectric point (pI): {protein_props['isoelectric_point']:.2f}")
            print(f"  GRAVY (hydropathy): {protein_props['gravy']:.4f}")
            ext_red, ext_ox = protein_props["extinction_coefficients"]
            print(f"  Extinction coeff (reduced/oxidized): {ext_red}/{ext_ox}")
            top_aas = ", ".join(f"{aa}:{float(pct):.2f}%" for aa, pct in protein_props["top_amino_acids"])
            print(f"  Top amino acids: {top_aas}")

        if orfs:
            print("\nProtein chemistry for top ORFs (up to 3):")
            for idx, orf in enumerate(orfs[:3], start=1):
                props = analyze_protein_properties(str(orf["protein"]))
                if "message" in props:
                    print(f"  ORF {idx}: {props['message']}")
                    continue
                print(
                    f"  ORF {idx} ({orf['frame']}, len={orf['aa_length']} aa): "
                    f"MW={float(props['molecular_weight']):.1f}, "
                    f"pI={float(props['isoelectric_point']):.2f}, "
                    f"GRAVY={float(props['gravy']):.3f}, "
                    f"instability={float(props['instability_index']):.2f}"
                )

    print("\nMutation Comparison")
    choice = input("Compare with another sequence? (y/n): ").strip().lower()

    if choice == "y":
        raw_dna2 = input("Enter second DNA sequence: ")
        dna2 = clean_sequence(raw_dna2)

        is_valid_2, invalid_chars_2 = validate_dna(dna2)
        if not is_valid_2:
            if not dna2:
                print("Invalid second sequence: input is empty.")
            else:
                print(
                    "Invalid second sequence. Only A, T, C, G are allowed. "
                    f"Found: {', '.join(sorted(invalid_chars_2))}"
                )
        else:
            mutations, note = compare_sequences(dna, dna2)
            if note:
                print(f"\nNote: {note}")

            if mutations:
                print("\nMutations found:")
                for pos, base1, base2 in mutations:
                    print(f"Position {pos}: {base1} -> {base2}")
            else:
                print("\nNo mutations found in compared region.")

    view_3d = input("\nGenerate a 3D DNA helix model? (y/n): ").strip().lower()
    if view_3d == "y":
        try:
            output_name = "dna_helix.png"
            dense_labels = input("Label every base pair? (y for all / n for every 5th): ").strip().lower()
            label_step = 1 if dense_labels == "y" else 5
            plot_dna_helix(dna, save_path=output_name, show_plot=True, label_every=label_step)
            print(f"Saved 3D model image as: {output_name}")
        except ImportError:
            print("matplotlib is not installed. Run: python3 -m pip install matplotlib")
        except Exception as exc:  # Keep CLI resilient for beginner workflows.
            print(f"Could not generate 3D model: {exc}")

    print("\nAnalysis complete.")


if __name__ == "__main__":
    main()

