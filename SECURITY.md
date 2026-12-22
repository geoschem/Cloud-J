# Security Policy

## Supported Versions

Cloud-J does not maintain long-term support branches. Security fixes are made only against the latest release and the `main` branch.

| Version        | Supported          |
| -------------- | ------------------ |
| Latest release | :white_check_mark: |
| Older releases | :x:                |

## Reporting a Vulnerability

Cloud-J is a Fortran radiative transfer library and standalone program. It does not run as a network service and does not handle authentication or secrets. Even so, if you discover a security vulnerability, please report it privately rather than opening a public GitHub issue. Examples include memory corruption triggered by a malformed input data file in `tables/`, or a weakness in the GitHub Actions workflows. To report it, use [GitHub's private vulnerability reporting](https://github.com/geoschem/Cloud-J/security/advisories/new) for this repository.

Please include:

- A description of the vulnerability and its potential impact
- Steps to reproduce it (a minimal input file or configuration that triggers the issue is ideal)
- The Cloud-J version or commit affected, and the compiler you used

Please do not disclose the issue publicly until the maintainers have had a chance to investigate and, if needed, issue a fix.

## What to Expect

The GEOS-Chem Support Team (GCST) and Michael Prather (UC Irvine) will acknowledge your report, investigate it, and work with you on a fix and a disclosure timeline. Cloud-J is maintained by a small team, so response times may vary, but security reports take priority over feature work. We will credit reporters when a fix is released, unless they prefer to remain anonymous.

For non-security bugs and user questions, please see [SUPPORT.md](SUPPORT.md) and open a [GitHub issue](https://github.com/geoschem/Cloud-J/issues/new/choose) instead.
