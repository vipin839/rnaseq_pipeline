# Contributing

Questions, problem reports and suggestions are welcome as issues; you do not need to write code.

## Before you report a wrong or failed result

Run `rnaseq-pipeline --check` and `rnaseq-pipeline --validate-project YOUR_PROJECT`, and copy what they print. Look at it before you
post: issues are public. Do not attach reads, access keys or unpublished results.

## Changing the program

1. Make a branch from `main`, and install the test tools: `pip install -e ".[dev]"`.
2. Write a test that fails without your change.
3. Make the change, and run the tests:

   ```bash
   ruff check src tests benchmarks packaging
   pytest tests/unit tests/security tests/failure        # about a minute
   pytest tests                                          # everything; needs the scientific programs
   ```

4. Describe what a user notices at the top of `CHANGELOG.md`: old behaviour, new behaviour, reason, consequence.
5. Open a pull request. It is merged when all checks are green.

Scientific rules (filters, limits, the statistical model, what the user must confirm) are not changed without an issue that
gives the reason first. The structure of the code is explained in [docs/DEVELOPER_GUIDE.md](docs/DEVELOPER_GUIDE.md), the release
steps in [docs/RELEASE.md](docs/RELEASE.md).

Contributions are published under the [MIT licence](LICENSE) of this project.
