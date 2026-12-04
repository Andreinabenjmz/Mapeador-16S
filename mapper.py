"""
mapper.py — Lógica de mapeo de secuencias de 16S rRNA contra una referencia.

Funciones puras (sin dependencia de Streamlit) para:
- Parsear archivos FASTA.
- Alinear cada secuencia contra el 16S de referencia (alineamiento local).
- Extraer coordenadas (inicio/fin) en la referencia.
- Determinar qué regiones variables (V1–V9) cubre cada secuencia.
- Clasificar cada secuencia según su utilidad para el árbol filogenético.
- Calcular la región común (intersección) para estimar el largo del
  alineamiento tras el recorte (trimming).
"""

from Bio.Align import PairwiseAligner

# Regiones variables del 16S rRNA, numeración de E. coli K-12
# (coordenadas aproximadas estándar; válidas también para Vibrio,
# cuyo 16S tiene longitud y estructura muy similares)
V_REGIONS = {
    "V1": (69, 99),
    "V2": (131, 209),
    "V3": (435, 497),
    "V4": (576, 682),
    "V5": (822, 879),
    "V6": (987, 1043),
    "V7": (1117, 1173),
    "V8": (1243, 1294),
    "V9": (1430, 1467),
}

# Categorías de recomendación
CAT_PRINCIPAL = "Árbol principal"
CAT_ACEPTABLE = "Principal (verificar cobertura)"
CAT_SUPLEMENTARIO = "Solo árbol suplementario"
CAT_RESECUENCIAR = "Re-secuenciar"


def parse_fasta(text):
    """Parsea texto FASTA. Devuelve lista de tuplas (nombre, secuencia)."""
    records = []
    name, seq_lines = None, []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(seq_lines)))
            name = line[1:].strip() or f"secuencia_{len(records) + 1}"
            seq_lines = []
        else:
            seq_lines.append(line)
    if name is not None:
        records.append((name, "".join(seq_lines)))
    # Limpiar: solo caracteres de ADN válidos, mayúsculas
    cleaned = []
    for n, s in records:
        s = "".join(c for c in s.upper() if c in "ACGTUN")
        if s:
            cleaned.append((n, s))
    return cleaned


def make_aligner():
    """Alineador local (Smith-Waterman) con scoring estándar para 16S."""
    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -1
    return aligner


def map_to_reference(ref_seq, query_seq, aligner=None):
    """
    Alinea query contra ref y devuelve dict con:
    start, end (1-based, en la referencia), identity (%), aligned_len.
    """
    if aligner is None:
        aligner = make_aligner()
    aln = aligner.align(ref_seq, query_seq)[0]
    t_blocks, q_blocks = aln.aligned
    ref_start = t_blocks[0][0] + 1
    ref_end = t_blocks[-1][1]
    matches, aligned_len = 0, 0
    for (ts, te), (qs, qe) in zip(t_blocks, q_blocks):
        seg_t, seg_q = ref_seq[ts:te], query_seq[qs:qe]
        aligned_len += len(seg_t)
        matches += sum(a == b for a, b in zip(seg_t, seg_q))
    identity = (matches / aligned_len * 100) if aligned_len else 0.0
    return {
        "start": ref_start,
        "end": ref_end,
        "identity": identity,
        "aligned_len": aligned_len,
    }


def v_regions_covered(start, end):
    """Regiones variables intersectadas por el intervalo [start, end]."""
    covered = []
    for vname, (vs, ve) in V_REGIONS.items():
        # Intersección real (no solo rozar el borde): al menos 10 pb dentro
        overlap = min(end, ve) - max(start, vs) + 1
        if overlap >= 10:
            covered.append(vname)
    return covered


def classify(length, n_v_regions, thr_main=1300, thr_ok=1000, min_v=3):
    """
    Regla de recomendación:
    - length >= thr_main            -> Árbol principal
    - thr_ok <= length < thr_main   -> Principal (verificar cobertura)
    - length < thr_ok y >= min_v regiones V -> Solo árbol suplementario
    - length < thr_ok y < min_v regiones V  -> Re-secuenciar
    """
    if length >= thr_main:
        return CAT_PRINCIPAL
    if length >= thr_ok:
        return CAT_ACEPTABLE
    if n_v_regions >= min_v:
        return CAT_SUPLEMENTARIO
    return CAT_RESECUENCIAR


def analyze_sequences(ref_seq, records, thr_main=1300, thr_ok=1000, min_v=3):
    """Procesa todas las secuencias. Devuelve lista de dicts con resultados."""
    aligner = make_aligner()
    results = []
    for name, seq in records:
        m = map_to_reference(ref_seq, seq, aligner)
        v_cov = v_regions_covered(m["start"], m["end"])
        cat = classify(len(seq), len(v_cov), thr_main, thr_ok, min_v)
        results.append({
            "Secuencia": name,
            "Longitud (pb)": len(seq),
            "Inicio en ref.": m["start"],
            "Fin en ref.": m["end"],
            "Identidad (%)": round(m["identity"], 2),
            "Regiones V": ", ".join(v_cov) if v_cov else "—",
            "Nº regiones V": len(v_cov),
            "Recomendación": cat,
            "_start": m["start"],
            "_end": m["end"],
        })
    return results


def common_region(results, categories=(CAT_PRINCIPAL, CAT_ACEPTABLE)):
    """
    Intersección de los intervalos mapeados de las secuencias incluidas.
    Estima la longitud útil del alineamiento tras el trimming.
    """
    selected = [r for r in results if r["Recomendación"] in categories]
    if not selected:
        return None
    cstart = max(r["_start"] for r in selected)
    cend = min(r["_end"] for r in selected)
    if cend <= cstart:
        return {"start": cstart, "end": cend, "length": 0, "n": len(selected)}
    return {"start": cstart, "end": cend, "length": cend - cstart + 1,
            "n": len(selected)}


def _overlap_bp(a, b):
    """Solapamiento (pb) entre los intervalos mapeados de dos secuencias."""
    ov = min(a["_end"], b["_end"]) - max(a["_start"], b["_start"]) + 1
    return max(0, ov)


def pairwise_overlaps(results):
    """
    Matriz NxN de solapamiento por pares (pb compartidos sobre la referencia).
    La diagonal contiene la longitud de cada secuencia.
    Devuelve (nombres, matriz) con el orden: longitud descendente.
    """
    rows = sorted(results, key=lambda r: -r["Longitud (pb)"])
    names = [r["Secuencia"] for r in rows]
    n = len(rows)
    mat = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j:
                mat[i][j] = rows[i]["Longitud (pb)"]
            else:
                mat[i][j] = _overlap_bp(rows[i], rows[j])
    return names, mat


def insufficient_pairs(results, min_overlap=200):
    """
    Pares de secuencias con solapamiento < min_overlap.
    Son pares que NO se pueden comparar de forma robusta en el mismo árbol.
    """
    pairs = []
    n = len(results)
    for i in range(n):
        for j in range(i + 1, n):
            ov = _overlap_bp(results[i], results[j])
            if ov < min_overlap:
                pairs.append((results[i]["Secuencia"],
                              results[j]["Secuencia"], ov))
    return sorted(pairs, key=lambda p: p[2])


def maximal_comparable_sets(results, min_overlap=200):
    """
    Conjuntos maximales de secuencias donde TODOS los pares se solapan
    >= min_overlap (cliques maximales del grafo de 'buen solapamiento',
    Bron–Kerbosch). Cada conjunto es un candidato viable para un árbol.
    Devuelve lista de listas de nombres, de mayor a menor tamaño.
    """
    n = len(results)
    names = [r["Secuencia"] for r in results]
    adj = [set() for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i != j and _overlap_bp(results[i], results[j]) >= min_overlap:
                adj[i].add(j)

    cliques = []

    def bronk(r, p, x):
        if not p and not x:
            cliques.append(r)
            return
        for v in list(p):
            bronk(r | {v}, p & adj[v], x & adj[v])
            p = p - {v}
            x = x | {v}

    bronk(set(), set(range(n)), set())
    sets = [sorted(names[v] for v in c) for c in cliques]
    sets.sort(key=lambda s: (-len(s), s))
    # Eliminar duplicados
    unique = []
    for s in sets:
        if s not in unique:
            unique.append(s)
    return unique


def build_overlap_heatmap(results, min_overlap=200):
    """
    Mapa de calor del solapamiento por pares (pb compartidos).
    Verde intenso = mucho solapamiento; rojo = por debajo del umbral;
    gris = diagonal (longitud de la secuencia).
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    from matplotlib.patches import Rectangle

    names, mat = pairwise_overlaps(results)
    n = len(names)
    vmax = max(max(row) for row in mat) or 1
    norm = Normalize(vmin=0, vmax=vmax)

    side = max(7.5, 0.5 * n + 2.5)
    fig, ax = plt.subplots(figsize=(side, side * 0.92))

    for i in range(n):
        for j in range(n):
            val = mat[i][j]
            if i == j:
                face = "#E0E0E0"
                txt_col = "#616161"
            elif val < min_overlap:
                face = "#C62828"
                txt_col = "white"
            else:
                t = norm(val)
                # Escala de verdes manual
                face = plt.cm.Greens(0.25 + 0.65 * t)
                txt_col = "white" if t > 0.55 else "#1B5E20"
            ax.add_patch(Rectangle((j, i), 1, 1, facecolor=face,
                                   edgecolor="white", linewidth=1.2))
            ax.text(j + 0.5, i + 0.5, str(val), ha="center", va="center",
                    fontsize=6 if n > 12 else 7.5, color=txt_col)

    ax.set_xlim(0, n)
    ax.set_ylim(n, 0)
    ax.set_xticks([k + 0.5 for k in range(n)])
    ax.set_yticks([k + 0.5 for k in range(n)])
    ax.set_xticklabels(names, rotation=90, fontsize=6.5)
    ax.set_yticklabels(names, fontsize=6.5)
    ax.xaxis.set_ticks_position("top")
    ax.set_title(f"Solapamiento por pares sobre el 16S de referencia (pb)\n"
                 f"Rojo = menos de {min_overlap} pb compartidos",
                 fontsize=11, pad=14)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(length=0)
    fig.tight_layout()
    return fig


def fetch_reference_fasta(accession, timeout=30):
    """Descarga un registro FASTA desde NCBI (efetch) por número de acceso."""
    import urllib.request
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
           f"?db=nuccore&id={accession}&rettype=fasta&retmode=text")
    return urllib.request.urlopen(url, timeout=timeout).read().decode()



def build_coverage_figure(results, ref_len, ref_name="Reference 16S"):
    """
    Publication-ready coverage figure in English: shaded V regions,
    sequences colored by phylogenetic analysis group (Backbone vs. pplacer).
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    # Map Spanish internal categories to English publication groups
    group_map = {
        CAT_PRINCIPAL: ("Included in ML backbone (≥1,340 bp; V1–V9)", "#2E7D32"),
        CAT_ACEPTABLE: ("Placed via pplacer (partial sequences)", "#EF6C00"),
        CAT_SUPLEMENTARIO: ("Placed via pplacer (partial sequences)", "#EF6C00"),
        CAT_RESECUENCIAR: ("Placed via pplacer (partial sequences)", "#EF6C00"),
    }

    rows = sorted(results, key=lambda r: -r["Longitud (pb)"])
    n = len(rows)
    fig_h = max(4.5, 0.42 * (n + 1) + 2.2)
    fig, ax = plt.subplots(figsize=(11, fig_h))

    # Shaded hypervariable regions (V1–V9)
    for vname, (vs, ve) in V_REGIONS.items():
        ax.axvspan(vs, ve, color="#9E9E9E", alpha=0.18, zorder=0)
        ax.text((vs + ve) / 2, -0.95, vname, ha="center", va="bottom",
                fontsize=8.5, fontweight="bold", color="#424242")

    # Reference sequence bar (row 0)
    ax.barh(0, ref_len, left=1, height=0.62, color="#1565C0", zorder=2)
    ax.text(ref_len + 12, 0, f"{ref_name} (reference)", va="center",
            fontsize=8, color="#1565C0", fontweight="bold")

    # Isolate bars
    yticks, ylabels = [0], [f"{ref_name} ({ref_len} bp)"]
    for i, r in enumerate(rows, start=1):
        _, color = group_map[r["Recomendación"]]
        ax.barh(i, r["_end"] - r["_start"] + 1, left=r["_start"],
                height=0.62, color=color, zorder=2)
        yticks.append(i)
        ylabels.append(f"{r['Secuencia']} ({r['Longitud (pb)']} bp)")

    ax.set_yticks(yticks)
    ax.set_yticklabels(ylabels, fontsize=8)
    ax.set_xlim(0, max(ref_len, 1550) * 1.12)
    ax.set_ylim(n + 1.2, -1.4)
    ax.set_xlabel("Position along the 16S rRNA gene (bp)", fontsize=10)
    ax.set_title("16S rRNA sequence coverage across hypervariable regions (V1–V9)",
                 fontsize=11, pad=12)
    ax.grid(axis="x", linestyle=":", alpha=0.4)

    legend = [
        Patch(facecolor="#1565C0", label="Reference 16S rRNA sequence"),
        Patch(facecolor="#2E7D32", label="ML backbone tree (nearly full-length, V1–V9)"),
        Patch(facecolor="#EF6C00", label="Phylogenetic placement via pplacer (partial)"),
    ]
    ax.legend(handles=legend, loc="lower right", fontsize=8.5,
              framealpha=0.95, title="Phylogenetic dataset", title_fontsize=8.5)
    fig.tight_layout()
    return fig