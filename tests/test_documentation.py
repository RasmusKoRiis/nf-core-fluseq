"""Check local documentation links and shared CSV documentation without network access."""

import re
import subprocess
from pathlib import Path
from urllib.parse import unquote, urlsplit


ROOT = Path(__file__).resolve().parents[1]


def tracked_docs():
    # Ignore private drafts and generated run directories in a developer's checkout.
    if not (ROOT / ".git").exists():
        return [ROOT / "README.md", ROOT / "CHANGELOG.md", *(ROOT / "docs").rglob("*.md")]
    paths = subprocess.check_output(
        ["git", "ls-files", "-z", "README.md", "CHANGELOG.md", "docs/*.md"], cwd=ROOT, text=True
    )
    return [ROOT / path for path in paths.split("\0") if path]


def test_documentation_index_and_links():
    docs = tracked_docs()
    index = ROOT / "docs/README.md"
    indexed = set()
    errors = []
    for source in docs:
        text = re.sub(r"^```.*?^```", "", source.read_text(), flags=re.M | re.S)
        for target in re.findall(r"\]\(([^)\s]+)\)", text):
            link = urlsplit(target)
            if link.scheme or link.netloc:
                continue
            dest = (source.parent / unquote(link.path)).resolve() if link.path else source
            if source == index:
                indexed.add(dest)
            if not dest.is_relative_to(ROOT) or not dest.exists():
                errors.append(f"{source.name} -> {target}")
            elif link.fragment and dest.suffix == ".md":
                headings = re.findall(r"^#+ +(.+)$", dest.read_text(), re.M)
                anchors = {re.sub(r"[^\w -]", "", h.lower()).replace(" ", "-") for h in headings}
                if unquote(link.fragment) not in anchors:
                    errors.append(f"{source.name} -> {target}")
    assert not errors, errors
    missing = [p.name for p in docs if p.parent == index.parent and p != index and p not in indexed]
    assert not missing, f"Link these guides from docs/README.md: {missing}"


def test_wrapper_revision_is_documented():
    makefile = (ROOT / "Makefile").read_text()
    revision = re.search(r"^WRAPPER_REV := ([0-9a-f]{40})$", makefile, re.M)
    assert revision, "Pin the wrapper adapter to a full commit SHA"
    url = "https://github.com/folkehelseinstituttet/ngs_scripts/tree/" + revision[1] + "/fluseq"
    assert url in (ROOT / "docs/releases.md").read_text()


def test_shared_names_match_flu_mapping():
    conventions = (ROOT / "docs/report_naming.md").read_text()
    shared = set(re.findall(r"^\| [^|]+\| `([^`]+)`", conventions, re.M))
    table = (ROOT / "docs/report_schema_v2.md").read_text()
    fields = set(re.findall(r"^\| `[^`]+` +\| `([^`]+)`", table, re.M))
    assert {"sample_id", "fasta_sample_name", "fasta_sample_uid", "run_id"} <= shared
    assert shared <= fields, f"Missing from the published CSV dictionary: {shared - fields}"
