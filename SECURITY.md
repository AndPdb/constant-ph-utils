# Security policy

## Supported versions

Security fixes are made in the latest release of constant-ph-utils. Older
releases are not updated.

## Reporting a vulnerability

Please do not report a vulnerability in a public issue. Report it privately
on GitHub (the site that hosts the repository) instead: in the repository's **Security** tab, choose **Report a
vulnerability**
([direct link](https://github.com/AndPdb/constant-ph-utils/security/advisories/new)).
Describe the problem, the version or commit, and how to reproduce it. The
report stays private until a fix is released, and you will get an answer in
the advisory.

## Scope

constant-ph-utils runs on your own computer, on files you give it: it opens
no network connection and runs no code from its input files. A vulnerability
would be, for example, an input file (an XVG file, that is, a plot file in the
text format that the molecular-dynamics program GROMACS writes, or
`lambdareference.dat`) crafted to make it run code, or to write files outside the output folders
you chose.

Wrong or unexpected scientific results are bugs, not vulnerabilities: please
open an [issue](https://github.com/AndPdb/constant-ph-utils/issues) for them.
