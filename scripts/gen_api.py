#!/usr/bin/env python3
"""Generate docs/api.html from docs/api.template.html, pkg.generated.mbti and /// docs.

The generated page lists every public declaration of every published package, so a
declaration the compiler exports can never be missing from the reference.
"""

from __future__ import annotations

import html
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
TEMPLATE = ROOT / "docs" / "api.template.html"
OUT = ROOT / "docs" / "api.html"
SRC = ROOT / "src"

PACKAGES = [
    ("", "Facade", "One-line entry points for the common pipeline steps, re-exported for callers who import only the root package."),
    ("spec", "Contracts and configuration", "Shared Refused error type, DspConfig with @moonknob three-tier resolution, and open StreamProcessor trait."),
    ("window", "Spectral windows", "Hann, Hamming, Blackman, Blackman-Harris, Kaiser, Tukey, Slepian DPSS and custom sample windows."),
    ("filter", "FIR, IIR and biquad filters", "Windowed-sinc and Parks-McClellan Remez FIR design, ZPK/SOS IIR cascades, full Audio EQ biquads, Jury stability checks, convolution and zero-phase filtering."),
    ("spectral", "Time-frequency analysis", "STFT and ISTFT, periodogram and Welch PSD, analytic Hilbert signal, phase unwrapping, peak detection and streaming Kaiser-sinc fractional resampling."),
    ("acoustic", "Acoustic features", "Mel/MFCC/LFCC/Gammatone features, CMVN, delta coefficients, CQT, chromagram, pYIN pitch, ITU-R BS.1770-5 LUFS/true-peak metering, MCRA/MMSE-LSA denoising, hangover VAD and LPC."),
    ("wavelet", "Wavelet transforms", "Discrete, stationary (à trous), wavelet packet and continuous wavelet transforms (Haar, Db2/4/6/8, Sym4, Coif2), 1D/2D multi-level decomposition, denoising and Morlet/Ricker CWT."),
    ("laws", "Machine-checked laws", "Z3 proof obligations for frame counts, bin counts, hop bounds, Jury stability, Remez extremal counts, resampling bounds, phase unwrapping, LUFS blocks, SWT invariance and wavelet packet node counts."),
]
ORDER = [name for name, _, _ in PACKAGES]
DESCRIPTIONS = {name: (title, blurb) for name, title, blurb in PACKAGES}

FACT_RE = re.compile(r'(data-fact="([a-z]+)"[^>]*>)([^<]*)(<)')
HEAD_RE = re.compile(
    r"^pub(?:\([a-z]+\))?\s+(?:async\s+)?(?:fn(?:\[[^\]]*\])?|struct|enum|suberror|trait|typealias|type|let)\s+([A-Za-z_][A-Za-z0-9_]*)",
    re.M,
)
KIND_RE = re.compile(r"^pub(?:\([a-z]+\))?\s+(?:async\s+)?(fn|struct|enum|suberror|trait|typealias|type|let)\b")


def read_meta() -> tuple[str, str]:
    mod = (ROOT / "moon.mod").read_text(encoding="utf-8")
    name = re.search(r'^name\s*=\s*"([^"]+)"', mod, re.M).group(1)
    version = re.search(r'^version\s*=\s*"([^"]+)"', mod, re.M).group(1)
    return name, version


def parse_mbti(path: pathlib.Path) -> list[dict]:
    """Split a generated interface into its public declaration blocks."""
    text = path.read_text(encoding="utf-8").replace("\r\n", "\n")
    blocks: list[list[str]] = []
    current: list[str] = []
    for line in text.splitlines():
        stripped = line.strip()
        if stripped.startswith("//") and not stripped.startswith("// Generated"):
            continue
        if stripped == "":
            if current:
                blocks.append(current)
                current = []
            continue
        if stripped == "package" or stripped.startswith("package ") or stripped == "import {":
            # Skip package/import headers: they run until their closing brace or line.
            if stripped == "import {" or stripped.startswith("package "):
                if stripped == "import {":
                    current = ["__skip__"]
                continue
        if current == ["__skip__"]:
            if stripped == "}":
                current = []
            continue
        current.append(line)
    if current:
        blocks.append(current)

    entries: list[dict] = []
    for block in blocks:
        lines = [l for l in block if not l.strip().startswith("//")]
        if not lines:
            continue
        first = lines[0].strip()
        if not (first.startswith("pub ") or first.startswith("pub(") or first.startswith("#derive")):
            continue
        body = "\n".join(lines)
        match = HEAD_RE.search(body)
        if not match:
            continue
        name = match.group(1)
        kind_match = KIND_RE.search(body)
        kind = kind_match.group(1) if kind_match else "decl"
        entries.append({"name": name, "kind": kind, "sig": body})
    return entries


def collect_docs(folder: pathlib.Path) -> dict[str, str]:
    docs: dict[str, str] = {}
    for path in sorted(folder.glob("*.mbt")):
        if path.name.endswith(("_test.mbt", "_wbtest.mbt")):
            continue
        pending: list[str] = []
        for line in path.read_text(encoding="utf-8").splitlines():
            stripped = line.strip()
            if stripped == "///|":
                pending = []
                continue
            if stripped.startswith("///"):
                text = stripped[3:].strip()
                if text and not text.startswith("```"):
                    pending.append(text)
                continue
            if stripped.startswith("#"):
                continue
            if not stripped:
                continue
            match = re.match(
                r"pub(?:\([a-z]+\))?\s+(?:async\s+)?(?:fn(?:\[[^\]]*\])?|struct|enum|suberror|trait|typealias|type|let)\s+([A-Za-z_][A-Za-z0-9_]*)",
                stripped,
            )
            if match and pending:
                docs[match.group(1)] = " ".join(pending)
            pending = []
    return docs


def collect_packages() -> list[dict]:
    found = {}
    for mbti in sorted(SRC.rglob("pkg.generated.mbti")):
        rel = mbti.parent.relative_to(SRC).as_posix()
        parts = rel.split("/")
        if rel == ".":
            key = ""
        elif "examples" in parts or "internal" in parts or len(parts) != 1:
            continue
        else:
            key = parts[0]
        found[key] = mbti
    unknown = sorted(set(found) - set(ORDER))
    if unknown:
        raise SystemExit(f"unclassified public packages: {', '.join(unknown)}")
    missing = [name for name in ORDER if name not in found]
    if missing:
        raise SystemExit(f"missing public packages: {', '.join(missing)}")
    module, _ = read_meta()
    packages = []
    for key in ORDER:
        mbti = found[key]
        entries = parse_mbti(mbti)
        docs = collect_docs(mbti.parent)
        if key == "":
            for other in ORDER:
                if other != "":
                    for k, v in collect_docs(found[other].parent).items():
                        docs.setdefault(k, v)
        pkg_name = module if key == "" else f"{module}/{key}"
        slug = "pkg-root" if key == "" else f"pkg-{key}"
        title, blurb = DESCRIPTIONS[key]
        packages.append(
            {
                "key": key,
                "name": pkg_name,
                "slug": slug,
                "title": title,
                "blurb": blurb,
                "entries": entries,
                "docs": docs,
            }
        )
    return packages


def facts_for(packages: list[dict], version: str) -> dict[str, str]:
    total = sum(len(p["entries"]) for p in packages)
    laws = next(len(p["entries"]) for p in packages if p["key"] == "laws")
    return {
        "version": f"v{version}",
        "packages": str(len(packages)),
        "declarations": str(total),
        "laws": str(laws),
    }


def apply_facts(text: str, facts: dict[str, str]) -> str:
    def repl(match: re.Match[str]) -> str:
        key = match.group(2)
        if key not in facts:
            return match.group(0)
        return f"{match.group(1)}{html.escape(facts[key])}{match.group(4)}"

    return FACT_RE.sub(repl, text)


def render_package(pkg: dict) -> str:
    entries = pkg["entries"]
    docs = pkg["docs"]
    rows = []
    for entry in entries:
        name = entry["name"]
        doc = docs.get(name, "")
        if doc:
            escaped = html.escape(doc)
            escaped = re.sub(r"`([^`]+)`", r"<code>\1</code>", escaped)
            doc_html = f'\n          <p class="decl-doc">{escaped}</p>'
        else:
            doc_html = '\n          <p class="decl-doc decl-doc-empty">No additional notes.</p>'
        anchor = f"decl-{pkg['key'] or 'root'}-{name}"
        rows.append(
            f'''        <article class="decl" id="{anchor}">
          <div class="decl-head">
            <span class="decl-kind kind-{entry["kind"]}">{html.escape(entry["kind"])}</span>
            <code class="decl-name">{html.escape(name)}</code>
            <a class="decl-anchor" href="#{anchor}" aria-label="Permalink to {html.escape(name)}">#</a>
          </div>
          <div class="decl-body">
            <pre class="decl-sig" data-lang="mbti">{html.escape(entry["sig"])}</pre>{doc_html}
          </div>
        </article>'''
        )
    return f'''    <section class="bay api-pkg" id="{pkg["slug"]}">
      <div class="bay-head">
        <span class="bay-title">{html.escape(pkg["name"])}</span>
        <span class="count-chip">{len(entries)} declarations</span>
      </div>
      <div class="pkg-intro">
        <h2>{html.escape(pkg["title"])}</h2>
        <p>{html.escape(pkg["blurb"])}</p>
      </div>
      <div class="decl-list">
{chr(10).join(rows)}
      </div>
    </section>'''


def update_other_pages(facts: dict[str, str]) -> None:
    for page in sorted((ROOT / "docs").glob("*.html")):
        if page.name in {"api.html", "api.template.html"}:
            continue
        text = page.read_text(encoding="utf-8")
        updated = apply_facts(text, facts)
        if updated != text:
            page.write_text(updated, encoding="utf-8", newline="\n")


def main() -> int:
    module, version = read_meta()
    packages = collect_packages()
    facts = facts_for(packages, version)
    total = int(facts["declarations"])

    template = TEMPLATE.read_text(encoding="utf-8")
    bay_links = "\n".join(
        f'      <a class="pkg-socket" href="#{pkg["slug"]}">'
        f'<span class="socket-led" aria-hidden="true"></span>'
        f'<span class="socket-path">/{html.escape(pkg["key"] or "root")}</span>'
        f'<span class="socket-count">{len(pkg["entries"])}</span></a>'
        for pkg in packages
    )
    sections = "\n".join(render_package(pkg) for pkg in packages)
    body_summary = (
        f"{total} public declarations across {len(packages)} packages, "
        f"generated from pkg.generated.mbti and /// comments."
    )
    page = (
        template.replace("<!--GEN_PKG_BAY-->", bay_links)
        .replace("<!--GEN_API-->", sections)
        .replace("<!--GEN_SUMMARY-->", html.escape(body_summary))
        .replace("<!--GEN_MATCH-->", f"{total} / {total}")
    )
    page = apply_facts(page, facts)

    # Every public declaration must be present on the generated page.
    missing = [
        f"{pkg['key'] or 'root'}.{entry['name']}"
        for pkg in packages
        for entry in pkg["entries"]
        if f'id="decl-{pkg["key"] or "root"}-{entry["name"]}"' not in page
    ]
    row_count = page.count('<article class="decl"')
    if missing or row_count != total:
        print(
            f"api.html is incomplete: {len(missing)} missing, {row_count}/{total} rows",
            file=sys.stderr,
        )
        for item in missing[:20]:
            print(f"  missing {item}", file=sys.stderr)
        return 1
    if "<!--GEN_" in page:
        print("api.template.html still has an unfilled placeholder", file=sys.stderr)
        return 1

    template_filled = apply_facts(template, facts)
    OUT.write_text(page, encoding="utf-8", newline="\n")
    update_other_pages(facts)
    print(
        f"wrote {OUT.relative_to(ROOT).as_posix()} "
        f"({len(packages)} packages, {total} declarations, template bytes {len(template_filled)})"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
