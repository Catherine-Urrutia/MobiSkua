# Contributing to MobiSkua

Thank you for your interest in MobiSkua. Bug reports, questions, suggestions and code are all
welcome.

## Reporting a problem or asking a question

Open an issue on [GitHub](https://github.com/Catherine-Urrutia/MobiSkua/issues). For a bug, please
include:

- the MobiSkua version (`mobiskua --version`), your operating system and how you installed it
  (Windows app or `pip`);
- the BLAST+ version (`blastn -version`), if the problem involves homology bands, gene families or
  `--find`;
- the command you ran, or the steps in the window, and the full error message;
- if possible, a small GenBank file or detector table that reproduces the problem. Public data
  (an NCBI accession) is best; do not upload data you are not allowed to share.

Requests for new input formats (other annotators or MGE detectors) are welcome: attach or link a
real example of the output, since formats often differ from their documentation.

## Contributing code

1. Fork the repository and create a branch from `main`.
2. Install MobiSkua in editable mode with the test dependencies, and BLAST+ (see the
   [README](README.md#installation)):

   ```bash
   pip install -e ".[test]"
   ```

3. Make your change, and add or update tests in `tests/`. A new reader of a detector or annotator
   format should come with a small real example of that format as a test fixture.
4. Run the test suite:

   ```bash
   pytest
   ```

5. Update the README if you change options or behaviour, and add a line to the `Unreleased`
   section of [CHANGELOG.md](CHANGELOG.md).
6. Open a pull request describing what the change does and why. GitHub Actions runs the tests on
   Linux, Windows and macOS.

Please keep the code compatible with Python 3.9 and with the command line and the window alike:
an option added to one should, where it makes sense, also be offered in the other, and saved in
the `.mobiskua.json` project file.

## Support and maintenance

MobiSkua is maintained by Catherine Urrutia on a best-effort basis. Issues are usually answered
within two weeks. Releases are tagged on GitHub (`vX.Y.Z`) and listed in
[CHANGELOG.md](CHANGELOG.md); version numbers follow [semantic versioning](https://semver.org/).

## Conduct

Be respectful and constructive with everyone in issues, pull requests and discussions. Harassment
or personal attacks are not accepted, and the maintainer may remove such content or block its
author.

## Licence

By contributing code you agree that it is released under the project's [MIT licence](LICENSE).
The logo (`logo3.jpg`) is not covered by that licence and must not be modified.
