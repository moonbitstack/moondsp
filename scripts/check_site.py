#!/usr/bin/env python3
"""Static checks for the moondsp documentation site.

Verifies the pages, logo, stylesheet rules, generated API coverage and that the
interactive page loads the compiled engine instead of reimplementing DSP in JS.
"""

from __future__ import annotations

import html
import pathlib
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from html.parser import HTMLParser

ROOT = pathlib.Path(__file__).resolve().parent.parent
DOCS = ROOT / "docs"
SCRIPTS = ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS))
import gen_api  # noqa: E402

PAGES = ["index.html", "guide.html", "api.html", "analyzer.html"]
EMOJI = re.compile(
    "[\U0001f000-\U0001faff\U00002600-\U000027bf\U0001f1e6-\U0001f1ff\U0000fe0f]"
)
CJK = re.compile("[\u3400-\u4dbf\u4e00-\u9fff\uf900-\ufaff]")


class Doc(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.tags: list[tuple[str, dict[str, str]]] = []
        self.text: list[str] = []
        self.ids: dict[str, int] = {}
        self.duplicate_ids: list[str] = []
        self._index = 0

    def handle_starttag(self, tag, attrs):
        attrs = {key: (value or "") for key, value in attrs}
        self.tags.append((tag, attrs))
        self._index += 1
        if "id" in attrs:
            if attrs["id"] in self.ids:
                self.duplicate_ids.append(attrs["id"])
            self.ids[attrs["id"]] = self._index

    def handle_startendtag(self, tag, attrs):
        self.handle_starttag(tag, attrs)

    def handle_data(self, data):
        self.text.append(data)


def parse(path: pathlib.Path) -> Doc:
    doc = Doc()
    doc.feed(path.read_text(encoding="utf-8"))
    return doc


def check_required(errors: list[str]) -> None:
    required = [
        "docs/index.html",
        "docs/guide.html",
        "docs/api.html",
        "docs/api.template.html",
        "docs/analyzer.html",
        "docs/assets/logo.svg",
        "docs/assets/logo-alt.svg",
        "docs/styles/instrument.css",
        "docs/scripts/instrument.js",
        "docs/scripts/logo.js",
        "docs/scripts/analyzer.js",
        "docs/scripts/hero.js",
        "docs/skills/moondsp/SKILL.md",
        "README.md",
        ".github/workflows/docs.yml",
    ]
    for rel in required:
        if not (ROOT / rel).exists():
            errors.append(f"missing file: {rel}")


def check_logo(errors: list[str]) -> None:
    ns = "{http://www.w3.org/2000/svg}"
    for filename in ("logo.svg", "logo-alt.svg"):
        path = DOCS / "assets" / filename
        if not path.exists():
            continue
        try:
            tree = ET.parse(path)
        except ET.ParseError as bad:
            errors.append(f"{filename}: not well-formed ({bad})")
            continue
        root = tree.getroot()
        if root.tag != f"{ns}svg":
            errors.append(f"{filename}: root element is not svg with namespace")
        if root.get("viewBox") != "0 0 128 128":
            errors.append(f"{filename}: expected viewBox 0 0 128 128")
        if root.find(f"{ns}title") is None:
            errors.append(f"{filename}: missing title element")
        if any(True for _ in root.iter(f"{ns}image")):
            errors.append(f"{filename}: embedded raster image")
        paths = list(root.iter(f"{ns}path"))
        if len(paths) < 2:
            errors.append(f"{filename}: expected continuous curved path shapes")
        if not any("C" in (p.get("d") or "") for p in paths):
            errors.append(f"{filename}: no cubic curve in path data")


def check_logo_swap(errors: list[str]) -> None:
    path = DOCS / "scripts" / "logo.js"
    if not path.exists():
        return
    text = path.read_text(encoding="utf-8")
    for needle in ("0.03", "logo-alt.svg", "[data-logo]"):
        if needle not in text:
            errors.append(f"logo.js: missing {needle!r}")
    css = "\n".join(p.read_text(encoding="utf-8") for p in (DOCS / "styles").glob("*.css"))
    if 'html[data-logo="alt"]' not in css:
        errors.append("css: missing pending alternate-logo rule")


def check_css(errors: list[str]) -> None:
    css_path = DOCS / "styles" / "instrument.css"
    if not css_path.exists():
        return
    entry = css_path.read_text(encoding="utf-8")
    for imported in re.findall(r'@import\s+url\("\./([^"]+)"\)', entry):
        if not (DOCS / "styles" / imported).exists():
            errors.append(f"css: missing imported stylesheet {imported}")
    layers = sorted((DOCS / "styles").glob("*.css"))
    css = "\n".join(layer.read_text(encoding="utf-8") for layer in layers)

    # Single-side colour bars may not carry a radius.
    for selector, body in re.findall(r"([^{}]+)\{([^{}]*)\}", css):
        sel = selector.strip()
        if re.search(r"border-(left|top)[^-]*:", body) and re.search(
            r"border-radius\s*:\s*(?!0(?:\s|;|$))", body
        ):
            errors.append(f"css: {sel[:60]!r} mixes single-side border with radius")

    # Standard scrollbar properties only inside the guarded block.
    guard = "@supports not selector(::-webkit-scrollbar)"
    if guard not in css:
        errors.append("css: missing guarded scrollbar fallback")
        outside = css
    else:
        start = css.index(guard)
        depth = 0
        end = len(css)
        for i in range(start, len(css)):
            if css[i] == "{":
                depth += 1
            elif css[i] == "}":
                depth -= 1
                if depth == 0:
                    end = i + 1
                    break
        outside = css[:start] + css[end:]
    for prop in ("scrollbar-width", "scrollbar-color"):
        for hit in re.finditer(prop, outside):
            line = outside[: hit.start()].count("\n") + 1
            errors.append(f"css: {prop} outside @supports guard near line {line}")

    for needle in (
        "font-variant-ligatures: no-contextual",
        "-webkit-user-select: none",
        "user-select: none",
        "-webkit-user-drag: none",
        "prefers-reduced-motion: reduce",
        "::-webkit-scrollbar",
        "html.at-top",
    ):
        if needle not in css:
            errors.append(f"css: missing {needle!r}")

    if "border-radius" not in css:
        errors.append("css: expected radius tokens on CRT bezel or keys")


def local_refs(doc: Doc) -> list[str]:
    refs = []
    for tag, attrs in doc.tags:
        for attr in ("href", "src"):
            value = attrs.get(attr, "")
            if not value or value.startswith(("http://", "https://", "mailto:", "data:", "#")):
                continue
            refs.append(value)
    return refs


def check_pages(errors: list[str]) -> dict[str, Doc]:
    parsed: dict[str, Doc] = {}
    for name in PAGES:
        path = DOCS / name
        if not path.exists():
            errors.append(f"{name}: missing")
            continue
        doc = parse(path)
        parsed[name] = doc
        tags = doc.tags
        if doc.duplicate_ids:
            errors.append(f"{name}: duplicate ids {sorted(set(doc.duplicate_ids))[:5]}")

        def has(tag: str, **want: str) -> bool:
            return any(
                t == tag and all(a.get(k) == v for k, v in want.items())
                for t, a in tags
            )

        if not has("html", lang="en"):
            errors.append(f"{name}: static language must be en")
        if not has("meta", charset="utf-8"):
            errors.append(f"{name}: missing meta charset")
        if not any(t == "meta" and a.get("name") == "viewport" for t, a in tags):
            errors.append(f"{name}: missing viewport")
        if not any(t == "title" for t, _ in tags):
            errors.append(f"{name}: missing title")
        if not any(t == "meta" and a.get("name") == "description" for t, a in tags):
            errors.append(f"{name}: missing description")

        icon = next(
            (a.get("href", "") for t, a in tags if t == "link" and a.get("rel") == "icon"),
            "",
        )
        if not icon:
            errors.append(f"{name}: no favicon")
        else:
            if not icon.startswith("data:image/svg+xml,"):
                errors.append(f"{name}: favicon is not an SVG data URI")
            if "xmlns='http://www.w3.org/2000/svg'" not in icon:
                errors.append(f"{name}: favicon data URI lacks xmlns with single quotes")
            if 'xmlns="' in icon:
                errors.append(f"{name}: favicon uses double quotes inside data URI")

        if not any(t == "link" and a.get("rel") == "stylesheet" for t, a in tags):
            errors.append(f"{name}: no stylesheet")
        if not any(t == "img" and a.get("src") == "./assets/logo.svg" for t, a in tags):
            errors.append(f"{name}: header/footer logo not linked")
        if not any(
            t == "img" and a.get("src") == "./assets/logo.svg" and "data-logo" in a
            for t, a in tags
        ):
            errors.append(f"{name}: logo images lack the data-logo hook")
        if not any(t == "script" and a.get("src") == "./scripts/logo.js" for t, a in tags):
            errors.append(f"{name}: logo variant script not linked")

        # Top and bottom repository entries.
        repo_links = [
            i
            for i, (t, a) in enumerate(tags)
            if t == "a" and "github.com/moonbitstack/moondsp" in a.get("href", "")
        ]
        if len(repo_links) < 2:
            errors.append(f"{name}: needs GitHub links at top and bottom")
        main_at = next((i for i, (t, a) in enumerate(tags) if t == "main" and a.get("id") == "main"), None)
        if main_at is None:
            errors.append(f"{name}: missing main#main")
        elif repo_links and not any(i < main_at for i in repo_links):
            errors.append(f"{name}: no repository link above main")
        if repo_links and not any(i > (main_at or 0) for i in repo_links):
            errors.append(f"{name}: no repository link below main")

        nav_targets = {"./index.html", "./guide.html", "./api.html", "./analyzer.html"}
        nav_links = [
            a.get("href")
            for t, a in tags
            if t == "a" and a.get("href") in nav_targets
        ]
        if set(nav_links) != nav_targets:
            errors.append(f"{name}: nav entries {sorted(set(nav_links))}")
        current = [a for t, a in tags if "aria-current" in a]
        if len(current) != 1:
            errors.append(f"{name}: expected one aria-current element, got {len(current)}")

        modes = {
            a.get("data-theme-opt")
            for t, a in tags
            if t == "button" and a.get("data-theme-opt")
        }
        if modes != {"system", "light", "dark", "scheduled"}:
            errors.append(f"{name}: theme options are {sorted(m for m in modes if m)}")
        for need in ("tz-control", "tz-button", "tz-list", "tz-search", "tz-clock", "tz-pop"):
            if need not in doc.ids:
                errors.append(f"{name}: missing #{need}")

        text = "".join(doc.text)
        found = EMOJI.findall(text)
        if found:
            errors.append(f"{name}: emoji in copy ({found[:4]})")
        if CJK.search(text):
            errors.append(f"{name}: Chinese text found in an English page")

        for tag, attrs in tags:
            for attr in ("data-theme-opt", "data-signal", "data-window", "data-filter", "data-feature"):
                if attr in attrs and CJK.search(attrs[attr]):
                    errors.append(f"{name}: CJK attribute {attr}")
            style = attrs.get("style", "")
            if style and re.search(r"border-(left|top)", style) and "border-radius" in style:
                errors.append(f"{name}: inline rule mixes single-side border and radius")

        for ref in local_refs(doc):
            target = ref.split("#", 1)[0]
            if target.startswith("./"):
                target = target[2:]
            if not target:
                continue
            if not (DOCS / target).exists():
                errors.append(f"{name}: missing local target {ref}")
        for t, a in tags:
            if t == "a":
                href = a.get("href", "")
                if href.startswith("#") and href[1:] not in doc.ids:
                    errors.append(f"{name}: broken anchor {href}")

    return parsed


def check_api(errors: list[str], parsed: dict[str, Doc]) -> None:
    packages = gen_api.collect_packages()
    module, version = gen_api.read_meta()
    facts = gen_api.facts_for(packages, version)
    total = sum(len(p["entries"]) for p in packages)
    api_path = DOCS / "api.html"
    if not api_path.exists():
        return
    api_text = api_path.read_text(encoding="utf-8")
    rows = api_text.count('<article class="decl"')
    if rows != total:
        errors.append(f"api.html: {rows} declarations rendered, expected {total}")
    for pkg in packages:
        slug = pkg["slug"]
        if f'id="{slug}"' not in api_text:
            errors.append(f"api.html: missing package section {slug}")
        for entry in pkg["entries"]:
            anchor = f'decl-{pkg["key"] or "root"}-{entry["name"]}'
            if f'id="{anchor}"' not in api_text:
                errors.append(f"api.html: missing declaration {anchor}")
    if "decl-doc-empty" in api_text:
        errors.append("api.html: some declarations have no doc comment")
    for name in ("index.html", "guide.html", "api.html", "analyzer.html"):
        text = (DOCS / name).read_text(encoding="utf-8")
        if "<!--GEN_" in text:
            errors.append(f"{name}: unfilled generator placeholder")
        for key, want in facts.items():
            for hit in re.finditer(
                r'data-fact="' + key + r'"[^>]*>([^<]*)<', text
            ):
                if hit.group(1) != want:
                    errors.append(
                        f"{name}: data-fact {key} is {hit.group(1)!r}, expected {want!r}"
                    )
    for region in ("data-lang=\"mbti\"",):
        if region not in api_text:
            errors.append("api.html: signatures are not marked as mbti")


def check_guide(errors: list[str], parsed: dict[str, Doc]) -> None:
    doc = parsed.get("guide.html")
    if not doc:
        return
    codes = [
        a
        for t, a in doc.tags
        if t == "pre" and a.get("data-lang") == "mbt"
    ]
    outs = [
        a
        for t, a in doc.tags
        if t == "pre" and a.get("data-lang") == "out"
    ]
    if len(codes) < 6:
        errors.append(f"guide.html: expected at least 6 compiled snippets, got {len(codes)}")
    if len(outs) < len(codes):
        errors.append("guide.html: every snippet needs a real output block")
    text = (DOCS / "guide.html").read_text(encoding="utf-8")
    for section in ("install", "windows", "filters", "spectra", "acoustic", "resample", "wavelets"):
        if f'id="{section}"' not in text:
            errors.append(f"guide.html: missing section #{section}")


def check_analyzer(errors: list[str], parsed: dict[str, Doc]) -> None:
    doc = parsed.get("analyzer.html")
    if not doc:
        return
    for need in (
        "scope-canvas",
        "spectrogram-canvas",
        "features-canvas",
        "sr-input",
        "cutoff-input",
        "engine-status",
        "signal-keys",
        "window-keys",
        "filter-keys",
        "feature-keys",
    ):
        if need not in doc.ids:
            errors.append(f"analyzer.html: missing #{need}")
    windows = sorted(
        a.get("data-window", "")
        for t, a in doc.tags
        if t == "button" and "data-window" in a
    )
    if windows != ["0", "1", "2"]:
        errors.append(f"analyzer.html: window controls are {windows}")
    filters = sorted(
        a.get("data-filter", "")
        for t, a in doc.tags
        if t == "button" and "data-filter" in a
    )
    if filters != ["0", "1"]:
        errors.append(f"analyzer.html: filter controls are {filters}")
    js = (DOCS / "scripts" / "analyzer.js").read_text(encoding="utf-8")
    if '../engine/moondsp.js' not in js:
        errors.append("analyzer.js: does not import the compiled engine")
    if "engine.analyze(" not in js:
        errors.append("analyzer.js: does not call the engine's analyze export")
    for forbidden in (r"\bMath\.sin\b", r"\bMath\.cos\b", r"function\s+fft\b", r"function\s+sosfilt\b", r"function\s+mfcc\b"):
        if re.search(forbidden, js):
            errors.append(f"analyzer.js: reimplements DSP in JS ({forbidden})")
    hero = (DOCS / "scripts" / "hero.js").read_text(encoding="utf-8")
    if '../engine/moondsp.js' not in hero or "engine.analyze(" not in hero:
        errors.append("hero.js: does not run the compiled engine")
    for forbidden in (r"\bMath\.sin\b", r"\bMath\.cos\b", r"function\s+fft\b"):
        if re.search(forbidden, hero):
            errors.append(f"hero.js: reimplements DSP in JS ({forbidden})")


def check_enhancements(errors: list[str], parsed: dict[str, Doc]) -> None:
    index = parsed.get("index.html")
    if index:
        for need in (
            "hero-scope",
            "hero-sr-dial",
            "hero-cut-dial",
            "hero-window-keys",
            "hero-sr",
            "hero-win",
            "hero-cut",
            "hero-level",
            "hero-level-value",
            "hero-peak",
            "hero-frames",
            "gallery-legend",
            "gallery-probe",
            "outro-title",
        ):
            if need not in index.ids:
                errors.append(f"index.html: missing #{need}")
        dials = sorted(
            a.get("data-hero-window", "")
            for t, a in index.tags
            if t == "button" and "data-hero-window" in a
        )
        if dials != ["0", "1", "2"]:
            errors.append(f"index.html: hero window keys are {dials}")
        switches = sorted(
            a.get("data-gallery-key", "")
            for t, a in index.tags
            if t == "button" and "data-gallery-key" in a
        )
        if switches != ["blackman", "hamming", "hann", "kaiser"]:
            errors.append(f"index.html: gallery keys are {switches}")
        leds = sum(
            1
            for t, a in index.tags
            if t == "span" and "led-seg" in (a.get("class") or "").split()
        )
        if leds != 12:
            errors.append(f"index.html: expected 12 level segments, got {leds}")
    analyzer = parsed.get("analyzer.html")
    if analyzer:
        for need in ("scope-probe", "spectrum-probe", "feature-probe"):
            if need not in analyzer.ids:
                errors.append(f"analyzer.html: missing #{need}")
    api = parsed.get("api.html")
    if api:
        for need in ("api-filter", "api-match", "api-empty"):
            if need not in api.ids:
                errors.append(f"api.html: missing #{need}")
        packages = gen_api.collect_packages()
        total = sum(len(pkg["entries"]) for pkg in packages)
        if f'id="api-match">{total} / {total}<' not in (DOCS / "api.html").read_text(encoding="utf-8"):
            errors.append(f"api.html: filter counter should start at {total} / {total}")
    css_dir = DOCS / "styles"
    if (css_dir / "instrument.css").exists():
        css = "\n".join(
            layer.read_text(encoding="utf-8") for layer in sorted(css_dir.glob("*.css"))
        )
        for needle in (".dial", ".tok-kw", ".api-search", "glass-drift", "bay-rise"):
            if needle not in css:
                errors.append(f"css: missing {needle!r} enhancement")
    for name in ("instrument.js", "logo.js", "hero.js", "analyzer.js"):
        path = DOCS / "scripts" / name
        if path.exists() and CJK.search(path.read_text(encoding="utf-8")):
            errors.append(f"{name}: Chinese text found in script")


def check_skills_readme(errors: list[str]) -> None:
    skill = DOCS / "skills" / "moondsp" / "SKILL.md"
    if skill.exists():
        text = skill.read_text(encoding="utf-8")
        if not text.startswith("---\n"):
            errors.append("SKILL.md: missing frontmatter")
        if 'name: moondsp' not in text or 'description:' not in text:
            errors.append("SKILL.md: frontmatter needs name and description")
        if CJK.search(text):
            errors.append("SKILL.md: Chinese text found")
    readme = ROOT / "README.md"
    if readme.exists():
        text = readme.read_text(encoding="utf-8")
        for link in (
            "https://moonbitstack.github.io/moondsp/",
            "https://moonbitstack.github.io/moondsp/guide.html",
            "https://moonbitstack.github.io/moondsp/api.html",
            "https://mooncakes.io/docs/moonbitstack/moondsp",
            "docs/assets/logo.svg",
        ):
            if link not in text:
                errors.append(f"README.md: missing {link}")
        if CJK.search(text):
            errors.append("README.md: Chinese text found")

    gitignore = (ROOT / ".gitignore").read_text(encoding="utf-8") if (ROOT / ".gitignore").exists() else ""
    if "docs/engine/" not in gitignore.splitlines():
        errors.append(".gitignore: docs/engine/ must be ignored")
    moonignore = (ROOT / ".moonignore").read_text(encoding="utf-8") if (ROOT / ".moonignore").exists() else ""
    if "src/examples/" not in moonignore:
        errors.append(".moonignore: src/examples/ must be excluded from publication")
    try:
        tracked = subprocess.run(
            ["git", "ls-files", "docs/engine"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        if tracked.returncode == 0 and tracked.stdout.strip():
            errors.append("docs/engine: compiled engine files are tracked")
    except OSError:
        pass

    workflow = ROOT / ".github" / "workflows" / "docs.yml"
    if workflow.exists():
        text = workflow.read_text(encoding="utf-8")
        for needle in (
            "name: Docs",
            "ubuntu-26.04",
            "actions/configure-pages@v6",
            "actions/upload-pages-artifact@v5",
            "actions/deploy-pages@v5",
            "scripts/gen_api.py",
            "scripts/check_snippets.py",
            "scripts/check_site.py",
            "src/examples/browser",
        ):
            if needle not in text:
                errors.append(f"docs.yml: missing {needle!r}")
        if "gh-pages" in text:
            errors.append("docs.yml: must not push a gh-pages branch")
    else:
        errors.append("docs.yml: missing")


def main() -> int:
    errors: list[str] = []
    check_required(errors)
    check_logo(errors)
    check_logo_swap(errors)
    check_css(errors)
    parsed = check_pages(errors)
    check_api(errors, parsed)
    check_guide(errors, parsed)
    check_analyzer(errors, parsed)
    check_enhancements(errors, parsed)
    check_skills_readme(errors)
    if errors:
        for item in errors:
            print(f"check_site: {item}", file=sys.stderr)
        print(f"check_site: {len(errors)} problem(s)", file=sys.stderr)
        return 1
    print(
        f"check_site: {len(PAGES)} pages, logo, stylesheet, API coverage and analyzer wiring OK"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
