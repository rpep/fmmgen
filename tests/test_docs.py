"""docs/options.md says that it has every option."""
import inspect
import re
from pathlib import Path

import pytest

import fmmgen
from fmmgen.kernel import Kernel, generate_kernel_code
from fmmgen.runtime import Tree
from fmmgen.sh import generate_sh_code

PAGE = Path(__file__).parents[1] / "docs" / "options.md"


@pytest.mark.parametrize("function", [
    fmmgen.FMM.__init__, fmmgen.FMM.build, Tree.__call__, Tree.errors, fmmgen.compare, fmmgen.generate,
    fmmgen.generate_code, generate_kernel_code, generate_sh_code, Kernel.__init__,
], ids=lambda f: f.__qualname__)
def test_every_option_is_listed(function):
    listed = set(re.findall(r"`(\w+)`", "\n".join(s for s in PAGE.read_text().splitlines() if s.startswith("|"))))
    options = [p.name for p in inspect.signature(function).parameters.values()
               if p.name not in ("self", "positions", "sources") and p.kind not in (p.VAR_KEYWORD, p.VAR_POSITIONAL)]
    assert options and not set(options) - listed
