# Instructions for AI agents

Before making changes, read CONTRIBUTING.md and follow it.
The key rules are summarised here.

## Building and Testing

- Build: ./configure; make
- Test: make check; make test-shlib-exports maintainer-check
- Also build and test with -fsanitize=address,undefined
- Only add tests for things likely to regress or that depend on external inputs, and keep
  them as small as possible.

## Code changes

- Never change the existing API or break the ABI: no changes to function signatures, struct
  layouts or enum values in public headers (htslib/*.h).
- Keep diffs minimal. Do not reformat, rename or re-comment code you are not changing.
- One logical change per PR.
- Commit messages should explain the intent of the change concisely.

## Commits and sign-off

- Contributions require a DCO sign-off (https://developercertificate.org/).
- Do NOT add `Signed-off-by` lines yourself. Ask the user to review the commits and sign
  them off with `git commit -s`.
- Add an `Assisted-by: AGENT_NAME-MODEL-VERSION` line.

## Bug fixes

- Do not submit fixes for API misuse. If the caller violated a precondition documented in the
  header (e.g. passing NULL or invalid parameters, or ignoring an earlier error return), it is
  not a bug.
- Security issues: do NOT open a public issue or PR, and do not post reproduction details
  publicly. Tell the user to email samtools@sanger.ac.uk.
- Include succinct reproduction steps in the issue or PR description.

## Larger changes

- For large changes or new features, stop and tell the user to open an issue to discuss it
  before writing a PR.
