"""Static check of the paper: generated numbers only, no loose references, no source that LITERATURE_GATE.md does not hold.

check(main.tex, {generated file name: text}) -> list of problems. Called by preflight.py --paper. No LaTeX needed, and no
replacement for a LaTeX run: overfull boxes and page breaks are not seen here.
"""
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
KNOWN = {"Lambda", "Phi", "Psi", "Sigma", "Delta", "Omega", "Gamma", "Theta", "Pi", "Xi", "Re", "Im", "Large", "LARGE", "Huge", "Pr", "AtBeginDocument",
         "Bigl", "Bigr", "DeclareMathOperator", "LTcapwidth"}
CHOSEN = {"0.25", "1.01", "1.335", "10.5281"}  # not results: length of the scale bar in figure 3, masses at which an orbit was verified, DOI prefix of Zenodo
FORBIDDEN = {r"first\s+spatial\s+(4|four)-body\s+brake": "novelty claim that LITERATURE_GATE.md forbids",
             r"(?<!un)stable\s+3/5": "'stable 3/5'", r"(?<!un)stable\s+orbits?\s+with\s+three": "'stable orbit with three'",
             r"(we|which|that)\s+(is|are|find|found|report)[^.]{0,40}(?<!un)(?<!not\s)linearly\s+stable\s+(4|four)-body": "stability claim",
             r"\?\?|TODO|FIXME": "unfinished text"}


def strip(text):
    return re.sub(r"(?<!\\)%.*", "", text)


def bib_entries(text):
    out = {}
    for m in re.finditer(r"@(\w+)\s*\{\s*([^,\s]+)\s*,(.*?)\n\}", strip(text), re.S):
        out[m[2]] = {k.lower(): v for k, v in re.findall(r"(\w+)\s*=\s*\{((?:[^{}]|\{[^{}]*\})*)\}", m[3])}
    return out


def check(main, generated):
    main = Path(main)
    folder, out = main.parent, []
    if not main.is_file():
        return [f"{main}: missing"]
    own, body, tables = [], "", []

    def expand(path):
        nonlocal body
        text = strip(path.read_text(encoding="utf-8"))
        own.append((path, text))
        pos = 0
        for m in re.finditer(r"\\input\{([^}]+)\}", text):
            body += text[pos:m.start()]
            pos = m.end()
            target = (folder / m[1]).resolve()
            target = target if target.suffix else target.with_suffix(".tex")
            if not target.is_file():
                out.append(f"\\input target missing: {m[1]}")
            elif target.name in generated and target.is_relative_to(HERE):
                if target.read_text(encoding="utf-8") != generated[target.name]:
                    out.append(f"{target.name}: differs from the text generated now")
                tables.append(target.name)
                body += generated[target.name]
            elif target.is_relative_to(folder.resolve()):
                expand(target)
            else:
                out.append(f"\\input of a file that no script generates: {m[1]}")
        body += text[pos:]
    expand(main)

    defined = re.findall(r"\\(?:re)?newcommand\*?\{?\\([A-Za-z]+)\}?", body) + re.findall(r"\\DeclareMathOperator\*?\{\\([A-Za-z]+)\}", body)
    out += [f"macro defined twice: \\{n}" for n in sorted({n for n in defined if defined.count(n) > 1})]
    for path, text in own:
        where = path.name
        out += [f"{where}: hand-written table" for _ in re.finditer(r"\\begin\{(tabular\*?|tabularx|longtable|array)\}", text)]
        out += [f"{where}: undefined macro \\{n}" for n in sorted(set(re.findall(r"\\([A-Z][A-Za-z]*)", text)) - set(defined) - KNOWN) if len(n) > 1]
        prose = re.sub(r"\\(documentclass|usepackage|geometry|includegraphics|hypersetup|setlength|input|vspace|hspace|resizebox|bibliography\w*)\*?(\[[^\]]*\])?(\{[^}]*\})+", "", text)
        prose = re.sub(r"\{?-?\d*\.\d+\\(textwidth|linewidth|baselineskip)\}?|\d+\.\d+(em|ex|pt|in|cm|mm)", "", prose)
        out += [f"{where}: number typed by hand: {n}" for n in sorted(set(re.findall(r"(?<![\w.])\d+\.\d{2,}", prose)) - CHOSEN)]
        for pattern, why in FORBIDDEN.items():
            out += [f"{where}: {why}: ...{' '.join(m[0].split())}..." for m in re.finditer(pattern, text, re.I)]
        for block in re.split(r"\n\s*\n", text):
            if len(re.findall(r"(?<!\\)\$", block)) % 2:
                out.append(f"{where}: odd number of $ near '{' '.join(block.split())[:60]}'")
        clean = re.sub(r"\\[{}]", "", text)
        if clean.count("{") != clean.count("}"):
            out.append(f"{where}: {clean.count('{')} opening and {clean.count('}')} closing braces")
    stack = []
    for kind, name in re.findall(r"\\(begin|end)\{([^}]+)\}", body):
        if kind == "begin":
            stack.append(name)
        elif not stack or stack.pop() != name:
            out.append(f"environment {name} closed out of order")
            break
    out += [f"environment never closed: {n}" for n in stack]

    labels = re.findall(r"\\label\{([^}]+)\}", body)
    refs = {r for m in re.findall(r"\\(?:eq|auto|c|C|page)?ref\{([^}]+)\}", body) for r in m.split(",")}
    out += [f"label twice: {x}" for x in sorted({x for x in labels if labels.count(x) > 1})] + [f"undefined reference: {r}" for r in sorted(refs - set(labels))]
    out += [f"figure or table never referred to: {x}" for x in labels if x.startswith(("fig:", "tab:")) and x not in refs]
    for g in re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", body):
        target = (folder / g).resolve()
        if not target.is_file() or target.suffix != ".pdf" or target.parent != HERE / "figures":
            out.append(f"figure is not a generated PDF: {g}")

    cites = {c.strip() for m in re.findall(r"\\cite[a-z]*\*?(?:\[[^\]]*\]){0,2}\{([^}]+)\}", body) for c in m.split(",")}
    gate, entries = (HERE / "LITERATURE_GATE.md").read_text(encoding="utf-8"), {}
    for b in re.findall(r"\\bibliography\{([^}]+)\}", body):
        path = folder / (b if b.endswith(".bib") else b + ".bib")
        if path.is_file():
            entries |= bib_entries(path.read_text(encoding="utf-8"))
        else:
            out.append(f"{path.name}: missing")
    out += [f"citation without entry: {c}" for c in sorted(cites - set(entries))] + [f"entry never cited: {c}" for c in sorted(set(entries) - cites)]
    for key, e in entries.items():
        out += [f"{key}: no {f}" for f in ("author", "title", "year") if not e.get(f)]
        if not any(e.get(f) for f in ("doi", "eprint", "isbn", "zbl")):
            out.append(f"{key}: no DOI, arXiv number, ISBN or zbMATH number")
        for f in ("doi", "eprint", "isbn", "zbl", "volume", "pages"):
            value = e.get(f, "").replace("--", "-")
            if value and value not in gate:
                out.append(f"{key}: {f} {value} is not in LITERATURE_GATE.md")
    return out


def selftest(main, generated):
    """Damage a copy of the paper in one place each; the check must object."""
    import tempfile
    main = Path(main).resolve()
    text, bib = main.read_text(encoding="utf-8"), (main.parent / "references.bib").read_text(encoding="utf-8")
    end = r"\end{document}"
    cases = {"typed number": (text.replace(end, "The value is 192.93.\n" + end), bib), "typed table": (text.replace(end, "\\begin{tabular}{l}1\\end{tabular}\n" + end), bib),
             "loose reference": (text.replace(end, "\\ref{sec:none}\n" + end), bib), "loose citation": (text.replace(end, "\\cite{Nobody2026}\n" + end), bib),
             "novelty claim": (text.replace(end, "the first spatial 4-body brake orbits\n" + end), bib), "undefined macro": (text.replace(end, "\\NoSuchNumber\n" + end), bib),
             "invented DOI": (text, bib.replace("doi = {10.", "doi = {10.9999/", 1)), "brace": (text.replace(end, "{\n" + end), bib)}
    out = []
    for label, (t, b) in cases.items():
        with tempfile.TemporaryDirectory(dir=main.parent) as tmp:  # one level deeper: lift the relative paths with it
            t = t.replace("{../", "{../../")
            (Path(tmp) / "main.tex").write_text(t, encoding="utf-8")
            (Path(tmp) / "references.bib").write_text(b, encoding="utf-8")
            if not set(check(Path(tmp) / "main.tex", generated)) - set(check(main, generated)):
                out.append(f"not detected in the paper: {label}")
    return out
