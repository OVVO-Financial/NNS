"""Export the R Markdown manuscript with the results of the same GitBook build.

Run after bookdown::render_book("index.Rmd", output_format="bookdown::gitbook").
The input directory defaults to book/_book. Only the rendered site receives a copy.
"""
import argparse
from collections import Counter, deque
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import unicodedata

from lxml import html
import yaml


BOOK = Path(__file__).resolve().parents[1]
SITE = "https://ovvo-financial.github.io/NNS/book/"
REPO = "https://github.com/OVVO-Financial/NNS"
EXPORT = "llms-full-book.txt"
FENCE = re.compile(r"^```([^\n]*)\n([\s\S]*?)^```[ \t]*$", re.M)
HEADING = re.compile(r"^(#{1,6}) (.+)$", re.M)
IMAGE = re.compile(r"^!\[(.+)\]\(([^)]+)\)$")
CITE = re.compile(r"\[(?:see )?-?@[\w-]+(?:; @[\w-]+)*\]|(?<!\\)@[\w-]+")
REF = re.compile(r"\\@ref\(([^)]+)\)")
MATH = re.compile(r"\\\((.*?)\\\)|\\\[(.*?)\\\]|\$\$(.*?)\$\$|\$([^$]+)\$", re.S)


def require(ok, why):
    if not ok:
        raise ValueError(why)


def compact(text):
    return "".join(text.split())


def letters(text):
    return "".join(c for c in unicodedata.normalize("NFKD", text.casefold()) if c.isalnum())


def math_tokens(text):
    text = re.sub(r"`[^`\n]*`", "", FENCE.sub("", text))
    require(not re.search(r"\\[()[\]]|\$", MATH.sub("", text)), "Unbalanced math delimiters")
    return [(bool(m[2] or m[3]), compact(m[1] or m[2] or m[3] or m[4])) for m in MATH.finditer(text)]


def output_text(node):
    return re.sub(r"^## ?", "", node.text_content(), flags=re.M)


def check_reading_text(text, page, label):
    # Independently parse the finished Markdown. Compare every cell separately
    # as well as the entire sequence of prose, headings, captions and formulas.
    encoded = subprocess.check_output(
        ["pandoc", "-f", "markdown+tex_math_single_backslash+tex_math_dollars",
         "-t", "html5", "--mathjax", "--no-highlight", "--wrap=none"],
        input=text.encode("utf-8"),
    )
    exported = html.fromstring(encoded.decode("utf-8"))
    expected = [output_text(n) for n in page.xpath(".//pre[not(@class)]")]
    actual = [code.removesuffix("\n") for lang, code in FENCE.findall(text) if lang == "text"]
    require(expected == actual, f"Numerical output differs in {label}")
    for root in (exported, page):
        # GitBook repeats the references at the foot of each chapter.
        for node in root.xpath('.//pre | .//*[@id="header"] | .//h3[following-sibling::*[1][@id="refs"]]'
                               ' | .//*[@id="refs"]'):
            node.drop_tree()

    def cells(root):
        return [compact(n.text_content()) for n in root.xpath(".//th | .//td")]

    require(cells(exported) == cells(page), f"Table cells differ in {label}")
    require(compact(exported.text_content()) == compact(page.text_content()),
            f"Text differs from GitBook in {label}")


def bibliography(path, page):
    # GitBook removes citation IDs from the combined reference list and may
    # print a DOI in place of a source URL. Recover both from the actual BibTeX.
    records = json.loads(subprocess.check_output(["pandoc", "-f", "bibtex", "-t", "csljson", path]))
    entries = page.xpath('.//div[@class="csl-entry"]')
    require(len(entries) == len(records), "Incomplete bibliography")
    keys, result = set(), []
    for entry in entries:
        text = entry.text_content().strip()
        hits = [rec for rec in records if letters(rec["title"]) in letters(text)]
        require(len(hits) == 1, f"Ambiguous bibliography entry: {text}")
        rec = hits[0]
        require(rec["id"] not in keys, f"Repeated reference: {text}")
        keys.add(rec["id"])
        for url in [a.get("href") for a in entry.xpath(".//a[@href]")] + [
            "https://doi.org/" + rec["DOI"] if rec.get("DOI") else "", rec.get("URL")
        ]:
            if url and url not in text:
                text += f" <{url}>"
        result.append(text)
    return keys, "\n\n".join(result)


@dataclass
class Heading:
    level: int
    title: str
    number: str
    anchor: str

    @property
    def label(self):
        return (self.number + " " + self.title).strip()

    @property
    def slug(self):
        # Markdown heading fragments. The chapter and section numbers are
        # part of each identifier, including for repeated section titles.
        return re.sub(r"[^\w -]", "", self.label.lower()).replace(" ", "-")

    def toc(self):
        return "    " * (self.level - 1) + f"- [{self.label}](#{self.slug})"


def load_pages(site):
    config = yaml.safe_load((BOOK / "_bookdown.yml").read_text(encoding="utf-8"))
    names = config["rmd_files"]
    require(len(names) == 30 and names[0] == "index.Rmd" and names[-1] == "references.Rmd"
            and all(n.startswith(f"chapter-{i:02}-") for i, n in enumerate(names[1:-1], 1)),
            "Expected the preface, chapters 1–28 and references in reading order")
    pages = {}
    for path in sorted(site.glob("*.html")):
        if path.name == "404.html":
            continue
        doc = html.fromstring(path.read_text(encoding="utf-8"))
        body, = doc.xpath('//section[contains(@class,"normal")]')
        heads = body.xpath('.//div[starts-with(@class,"section level")]/*['
                           'self::h1 or self::h2 or self::h3 or self::h4 or self::h5 or self::h6]')
        number = heads[0].getparent().get("number")
        i = int(number) if number else {"index": 0, "references": 29}[path.stem]
        require(i not in pages, f"Duplicate chapter {i}")
        pages[i] = body, heads
    require(set(pages) == set(range(len(names))), "Missing or unexpected GitBook page")
    chapters, headings = [], {}
    for i, name in enumerate(names):
        raw = (BOOK / name).read_text(encoding="utf-8")
        if raw.startswith("---\n"):
            _, front, raw = raw.split("---\n", 2)
            if i == 0:
                metadata = yaml.safe_load(front)
            else:
                require(set(yaml.safe_load(front)) == {"output"}, f"Unexpected front matter in {name}")
        body, heads = pages[i]
        titles = HEADING.findall(FENCE.sub("", raw))
        section = []
        for (marks, title), node in zip(titles, heads, strict=True):
            title = re.sub(r" \{(?:#[^}]+|-)\}$", "", title.strip())
            number = "".join(node.xpath('./span[@class="header-section-number"]//text()'))
            anchor = node.getparent().get("id")
            h = Heading(len(marks), title, number, anchor)
            require(node.tag == f"h{h.level}" and letters(node.text_content()) == letters(h.label),
                    f"Source and published headings disagree: {title}")
            require(anchor and anchor not in headings, f"Invalid or duplicate section ID: {anchor}")
            section.append(h)
            headings[anchor] = h
        chapters.append((raw, body, section))
    require(len({h.slug for h in headings.values()}) == len(headings), "Duplicate Markdown fragment")
    return metadata, chapters, headings


class Chapter:
    def __init__(self, site, page, figures, stats):
        self.site = site
        self.page = page
        self.figures = figures
        self.stats = stats
        self.additions = []
        self.media = deque(page.xpath(".//pre | .//img"))
        self.citations = deque(page.xpath('.//span[@class="citation"]'))

    def figure(self, path, caption, code=None):
        node = self.media.popleft()
        require(node.tag == "img" and node.get("src") == path and caption, f"Missing figure: {path}")
        image = (self.site / path).read_bytes()
        require(image.startswith(b"\x89PNG\r\n\x1a\n"), f"Invalid PNG: {path}")
        if code is None:
            require(letters(caption) == letters(node.get("alt")), f"Figure caption changed: {path}")
        # Check the plot's generating chunk instead of hashing device-specific rasterization.
        info = self.figures.pop(path)
        digest = sha256(code.encode() if code is not None else image).hexdigest()
        require(info["description"].strip() and digest == info["sha256"],
                f"Check the supplemental description against the updated figure: {path}")
        self.stats["figures"] += 1
        supplement = (f'[Image]({SITE}{path})\n\n'
                      f'> **Supplemental figure description.** {info["description"]}')
        # The unnumbered plot uses its own title from the R code.
        self.additions.append(supplement if code is None else f"{caption}\n\n{supplement}")
        return f"{caption}\n\n{supplement}"

    def code(self, language, source):
        if language == "{=latex}":
            require(source.startswith(r"\vskip ") and len(source.splitlines()) == 1,
                    "Unrecognized raw LaTeX block")
            return ""
        chunk = language.startswith("{r ")
        lang = "r" if chunk else language
        require(lang in ("r", "python", "bash"), f"Unknown example language: {lang}")
        # knitr can split one input block at several printed results. Consume
        # its echoed lines in order, retaining source indentation and comments.
        lines = deque(source.strip("\n").splitlines())
        blocks = []
        while lines:
            node = self.media.popleft()
            require(node.tag == "pre" and lang in node.get("class", "").split(),
                    f"Missing {lang} example near {lines[0]}")
            code = []
            for rendered in node.text_content().strip("\n").splitlines():
                while lines and not lines[0].strip() and rendered.strip():
                    code.append(lines.popleft())
                require(lines and rendered.rstrip() == lines[0].rstrip(), f"Code differs near {rendered}")
                code.append(lines.popleft())
            require(code, "Empty example")
            blocks.append("```" + lang + "\n" + "\n".join(code).strip("\n") + "\n```")
            self.stats[lang] += 1
            while self.media and self.media[0].tag == "pre" and not self.media[0].get("class"):
                require(chunk, "Unexpected output after a literal example")
                result = output_text(self.media.popleft())
                blocks.append(f"```text\n{result}\n```")
                self.stats["outputs"] += 1
        if chunk and self.media and self.media[0].tag == "img":
            path = self.media[0].get("src")
            if path.startswith("nns-book_files/"):
                title = re.search(r'^\s*main\s*=\s*"([^"]+)"', source, re.M)
                require(title, f"Missing plot title: {path}")
                blocks.append(self.figure(path, title[1], source))
        return "\n\n".join(blocks)

    def export(self, raw, section, headings, keys):
        def citation(match):
            node = self.citations.popleft()
            cited = re.findall(r"@([\w-]+)", match[0])
            links = [a.get("href").split("#ref-")[-1] for a in node.xpath(".//a[@href]")]
            require(sorted(cited) == sorted(links) and keys.issuperset(cited),
                    f"Unresolved citation: {match[0]}")
            self.stats["citations"] += 1
            return node.text_content().replace("\xa0", " ")

        def reference(match):
            dest = headings[match[1]]
            require(dest.number and any(a.get("href").endswith("#" + dest.anchor)
                                        and a.text_content() == dest.number
                                        for a in self.page.xpath(".//a[@href]")),
                    f"Unresolved section: {match[1]}")
            self.stats["references"] += 1
            return f"[{dest.number}](#{dest.slug})"

        titles = deque(section)

        def prose(text):
            result = []
            for line in text.split("\n"):
                if line in ("---", "<center>", "</center>",
                            r"\markboth{\MakeUppercase{References}}{\MakeUppercase{References}}"):
                    continue
                if HEADING.fullmatch(line):
                    h = titles.popleft()
                    line = "#" * h.level + " " + h.label
                line = REF.sub(reference, CITE.sub(citation, line))
                if match := IMAGE.fullmatch(line):
                    line = self.figure(match[2], match[1])
                result.append(line)
            # A standalone '=' or '-' in a derivation is a Setext heading
            # marker for Markdown readers without a TeX extension.
            return re.sub(r"\n([=+-])\n", r" \1\n", "\n".join(result))

        start, parts = 0, []
        for fence in FENCE.finditer(raw):
            parts.extend((prose(raw[start:fence.start()]), self.code(*fence.groups())))
            start = fence.end()
        parts.append(prose(raw[start:]))
        require(not (titles or self.media or self.citations), f"Unconsumed content in {section[0].label}")
        text = "".join(parts).strip()
        # Compare actual math in order, including display vs inline, with
        # both the source and the corresponding MathJax spans in GitBook.
        original = math_tokens(raw)
        published = [(n.get("class") == "math display", compact(n.text_content().strip()[2:-2]))
                     for n in self.page.xpath('.//span[starts-with(@class,"math ")]')]
        authored = text
        for extra in self.additions:
            require(authored.count(extra) == 1, "Missing or duplicate figure supplement")
            authored = authored.replace(extra, "")
        require(original == published == math_tokens(authored), f"Math differs in {section[0].label}")
        self.stats["math"] += len(original)
        rows = re.findall(r"^\|.*\| *$", text, re.M)
        tables = self.page.xpath(".//table")
        require(len(rows) == len(self.page.xpath(".//table//tr")) + len(tables),
                f"Table rows differ in {section[0].label}")
        self.stats["tables"] += len(tables)
        check_reading_text(authored, self.page, section[0].label)
        self.stats["source examples"] += sum(f[1] != "{=latex}" for f in FENCE.finditer(raw))
        return text


def build(site):
    meta, chapters, headings = load_pages(site)
    keys, refs = bibliography(BOOK / meta["bibliography"], chapters[-1][1])
    figures = json.loads((BOOK / "scripts/figure-descriptions.json").read_text(encoding="utf-8"))
    stats = Counter(chapters=28, headings=len(headings), bibliography=len(keys))
    sha = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=BOOK, text=True).strip()
    header = (f'# {meta["title"]}\n\n'
              f'Author: {meta["author"]}  \nEdition: {meta["subtitle"]}  \n'
              f'Publication: {meta["date"]}, online edition  \n'
              f'Canonical book: {SITE}  \nSource repository: {REPO}  \n'
              f'Source commit: {sha}  \nCopyright: © {meta["date"]} {meta["author"]}')
    toc = "## Table of Contents\n\n" + "\n".join(h.toc() for h in headings.values())
    parts = [header, toc]
    for raw, body, section in chapters:
        chapter = Chapter(site, body, figures, stats)
        parts.append(chapter.export(raw, section, headings, keys))
    require(not figures, f"Missing figures: {list(figures)}")
    text = "\n\n".join(parts + [refs]) + "\n"
    prose = FENCE.sub("", text)
    require(not re.search(r"```|`r |\\@ref|\\markboth|\\(?:new|clear)page|</?center>|"
                          r"\{#[^}]+\}|!\[|<!--|^---$|@[\w-]+|\?\?\?", prose, re.M),
            "Unresolved markup, citation or fence")
    math_tokens(text)
    require(len(FENCE.findall(text)) == sum(stats[k] for k in ("r", "python", "bash", "outputs")),
            "Code fences do not match published examples and outputs")
    require(set(re.findall(r"\]\(#([^)]*)\)", prose)) == {h.slug for h in headings.values()},
            "Unresolved or missing section link")
    return text, stats


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site", type=Path, default=BOOK / "_book")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = args.output or args.site / EXPORT
    text, counts = build(args.site)
    data = text.encode("utf-8")
    output.write_bytes(data)
    print(f"{output}: {len(data)} bytes, {len(text.split())} whitespace-separated words")
    print(", ".join(f"{v} {k}" for k, v in counts.items()))
