from pathlib import Path

def find_repo_root(start: Path) -> Path:
    p = start.resolve()
    if p.is_file():
        p = p.parent
    while True:
        if (p / ".project-root.txt").is_file():
            return p
        if p.parent == p:
            raise RuntimeError(f"Could not find repo root above: {start}")
        p = p.parent

def get_data_beam_dir(repo_root: Path) -> Path:
    d = repo_root / "data" / "01_beam_model"
    d.mkdir(parents=True, exist_ok=True)
    return d
