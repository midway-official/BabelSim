"""Pack optional, runnable example cases into the CLI without a runtime source-tree dependency."""
import json
from pathlib import Path

print('#include "io/catalog.h"')
print('namespace babelsim::io {')
print('const TemplateFile templates[] = {')
for entry in sorted(Path("templates").glob("*/case.bs")):
    folder = entry.parent
    if entry.read_text().strip() != f"solver {folder.name}":
        raise ValueError(f"{entry} must select {folder.name}")
    for pattern in ("*.bs", "mesh/*.mesh", "fields/initial/*.field", "physics/*.bs", "numerics/*.bs"):
        for path in sorted(folder.glob(pattern)):
            fields = (folder.name, path.relative_to(folder).as_posix(), path.read_text())
            print('    {' + ', '.join(json.dumps(value, ensure_ascii=False) for value in fields) + '},')
print('    {nullptr, nullptr, nullptr}')
print('};')
print('} // namespace babelsim::io')
