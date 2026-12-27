# Development

The project uses [uv](https://docs.astral.sh/uv/) for dependency management. To set up a
development environment and run the test suite:

```bash
git submodule update --init
uv sync
uv run pytest tests
uv run ruff check fmmgen tests
```

Install the git hooks once to run the same lint on every commit and again before every push,
so a push with failing lint is refused locally:

```bash
uv run pre-commit install
```

(`git push --no-verify` skips the hook; the `lint` job in CI is the check that cannot be skipped.)

## These pages

They are built with [Sphinx](https://www.sphinx-doc.org) from the Markdown files in `docs`, and the
[Python reference](reference.md) from docstrings. To see them as you write:

```bash
uv run --group docs sphinx-build -W docs docs/_build
```

and open `docs/_build/index.html`. CI builds them for each pull request, where a warning, such as for a link to a page that
does not exist, is an error. Merging to `master` publishes them.
