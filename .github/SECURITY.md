# Security Policy

## Reporting a vulnerability

Please report security issues **privately**. Do not open a public GitHub issue
for them.

- **Preferred:** use the
  [Report a vulnerability](https://github.com/compbiomed/singleCellTK/security/advisories/new)
  form on this repository's Security tab. Only you and the maintainers can see
  the report.
- **If you can't use the form:** email the maintainer, Joshua David Campbell,
  at <camp@bu.edu>.

Include a description, steps to reproduce, and the affected version
(`packageVersion("singleCellTK")`). You should receive a response within 30
days.

## Supported versions

| Version | Security fixes |
|---|---|
| Current Bioconductor release (`RELEASE_X_Y` branch) | Yes |
| Bioconductor devel (`devel` branch) | Yes |
| Older releases | No |

If you use an older release, update to the current one to get security fixes.

## Scope

singleCellTK is an R/Bioconductor package with a Shiny app and a command-line
QC pipeline. Relevant issues include code execution through crafted input
files, unsafe handling of downloaded data, and exposure of local files
through the Shiny app.

## Hosting the Shiny app for other people

The app is made for one person using it on their own computer. If you run it
for others, for example with Shiny Server, in a container, or on a lab server:

- Put a login in front of it.
- Keep singleCellTK and its dependencies up to date.
- Use R 4.4.0 or later.
- Only accept files from people you trust.
- Turn off browsing of the server's files: start the app with
  `singleCellTK(allowLocalFileAccess = FALSE)`, or set the environment variable
  `SCTK_ALLOW_LOCAL_FILE_ACCESS=false` if you run the app folder directly.
