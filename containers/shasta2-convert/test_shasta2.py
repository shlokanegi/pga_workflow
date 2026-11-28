import sys
import click
import json


def print_header(title: str) -> None:
    print("\n" + "=" * 60)
    print(title)
    print("=" * 60)


@click.group()
def cli():
    """A script for testing shasta2 and converting anchors."""
    pass


@cli.command()
def check():
    """Checks the shasta2 installation and prints module information."""
    print_header("Python runtime")
    print(sys.version)

    # Ensure current directory is importable
    if "." not in sys.path:
        sys.path.append(".")

    print_header("Import shasta2")
    try:
        import shasta2  # type: ignore
    except Exception as exc:
        print(f"Import failed: {exc}")
        sys.exit(1)

    print("Imported module file:", getattr(shasta2, "__file__", None))
    doc = getattr(shasta2, "__doc__", None) or ""
    print("Docstring (first 200 chars):", doc.strip()[:200])

    print_header("Module attributes (sample)")
    public_attrs = [a for a in dir(shasta2) if not a.startswith("_")]
    print("Count:", len(public_attrs))
    print("First 25:", public_attrs[:25])

    print_header("Common version info (if available)")
    for name in ("__version__", "VERSION", "version"):
        if hasattr(shasta2, name):
            try:
                value = getattr(shasta2, name)
                print(f"{name}:", value)
            except Exception as exc:
                print(f"{name} exists but could not be read: {exc}")

    for callable_name in ("version", "getVersion"):
        if hasattr(shasta2, callable_name):
            fn = getattr(shasta2, callable_name)
            if callable(fn):
                try:
                    result = fn()
                    print(f"{callable_name}():", result)
                except TypeError:
                    print(f"{callable_name} exists but requires arguments")
                except Exception as exc:
                    print(f"{callable_name} call raised: {exc}")

    print_header("Done")


def load_read_name_to_index(reads_fasta: str) -> dict[str, int]:
    """Map FASTA read names to 0-based indices (Shasta oriented-read index)."""
    name_to_index: dict[str, int] = {}
    with open(reads_fasta) as f:
        index = 0
        for line in f:
            if line.startswith(">"):
                name = line[1:].strip().split()[0]
                name_to_index[name] = index
                index += 1
    if not name_to_index:
        raise ValueError(f"No reads found in FASTA: {reads_fasta}")
    return name_to_index


def resolve_read_id(read_id, name_to_index: dict[str, int] | None) -> int:
    if isinstance(read_id, int):
        return read_id
    if isinstance(read_id, str):
        if name_to_index is None:
            raise ValueError(
                f"Read id '{read_id}' is a name/UUID; pass --reads-fasta to map names to Shasta read indices."
            )
        if read_id not in name_to_index:
            raise KeyError(f"Read name '{read_id}' not found in --reads-fasta")
        return name_to_index[read_id]
    raise TypeError(f"Unsupported read id type: {type(read_id)}")


@cli.command()
@click.option("--anchors-json", required=True, type=click.Path(exists=True, dir_okay=False), help="Input anchors JSON file.")
@click.option("--output-name", required=True, type=str, help="Base name for the output .toc and .data files (e.g., 'MyAnchors').")
@click.option(
    "--reads-fasta",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Subregion FASTA used by Shasta2; required when anchor JSON uses read names/UUIDs.",
)
def convert(anchors_json, output_name, reads_fasta):
    """Converts anchors from JSON format to shasta2's ExternalAnchors format."""
    print_header(f"Converting {anchors_json} to Shasta anchors")

    try:
        import shasta2
    except ImportError as e:
        print(f"Error: Failed to import shasta2. Please ensure it is installed. ({e})")
        sys.exit(1)

    name_to_index = load_read_name_to_index(reads_fasta) if reads_fasta else None
    if name_to_index is not None:
        print(f"Loaded {len(name_to_index)} reads from {reads_fasta}")

    anchors = shasta2.ExternalAnchors(output_name)

    try:
        with open(anchors_json, 'r') as f:
            all_data = json.load(f)

        for data in all_data:
            if not isinstance(data, list) or len(data) < 2:
                continue
            
            anchor_name = data[0]  # First element is the anchor name
            anchor_reads = data[1]  # Second element is the reads list

            anchors.beginNewAnchor(anchor_name)
            for read_info in anchor_reads:
                read_id, strand, start_pos, _ = read_info[:4]
                anchors.addOrientedRead(
                    resolve_read_id(read_id, name_to_index),
                    int(strand),
                    int(start_pos),
                )
    except (json.JSONDecodeError, IndexError, TypeError, ValueError, KeyError) as e:
        print(f"Error processing JSON file: {e}", file=sys.stderr)
        sys.exit(1)

    print(f"Shasta anchors created: {output_name}.toc, {output_name}.data")
    print_header("Done")


if __name__ == "__main__":
    cli()


