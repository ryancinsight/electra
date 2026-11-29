"""List compiler-visible Electra signatures and physical representations for review.

Run against public rustdoc JSON produced from one revision, as described in
docs/physical-interfaces.md. Emit JSON Lines so a reviewer can compare revisions.
"""
import argparse
import json
from pathlib import Path
import tomllib


def kinds(node):
    """Walk nested signature types, including provider callbacks and generic bounds."""
    if isinstance(node, list):
        for child in node:
            yield from kinds(child)
    elif isinstance(node, dict):
        for key, child in node.items():
            if key in ("path", "primitive", "generic") and isinstance(child, str):
                yield child
            else:
                yield from kinds(child)


def interfaces(document):
    for item in document["index"].values():
        if item["crate_id"] != 0 or not item["span"]:
            continue
        kind, value = next(iter(item["inner"].items()))
        if kind == "function":
            signature = value["sig"]
        elif kind in {"struct_field", "type_alias", "assoc_type", "assoc_const"}:
            signature = value
        else:
            continue
        filename = Path(item["span"]["filename"]).as_posix().replace("\\", "/")
        yield {
            "source": filename.split("/src/")[-1].removeprefix("src/"),
            "line": item["span"]["begin"][0],
            "item": item["name"],
            "kind": kind,
            "types": sorted(set(kinds(signature))),
        }


def libraries(root):
    workspace = tomllib.loads((root / "Cargo.toml").read_text("utf-8"))["workspace"]
    paths = [root / relative for relative in workspace["members"]]
    paths.extend(p.parent for p in (root / "integrations").glob("*/Cargo.toml"))
    for path in paths:
        package = tomllib.loads((path / "Cargo.toml").read_text("utf-8"))
        library = package.get("lib", {})
        if (path / library.get("path", "src/lib.rs")).is_file():
            yield library.get("name", package["package"]["name"].replace("-", "_"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rustdoc", type=Path)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    version = tomllib.loads((root / "Cargo.toml").read_text("utf-8"))["workspace"]["package"]["version"]
    for library in sorted(libraries(root)):
        with (args.rustdoc / f"{library}.json").open(encoding="utf-8") as stream:
            document = json.load(stream)
        if (document["includes_private"] or document["crate_version"] != version
                or document["index"][str(document["root"])]["name"] != library):
            parser.error(f"{library} needs public rustdoc from the reviewed {version} checkout")
        rows = sorted(interfaces(document), key=lambda row: (row["source"], row["line"], row["kind"]))
        for row in rows:
            print(json.dumps({"crate": library, **row}, sort_keys=True))


if __name__ == "__main__":
    main()
