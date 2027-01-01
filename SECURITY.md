# Security

## Supported versions

| Version | Fixes |
|---|---|
| 1.2.x | yes |
| older | no, please upgrade |

## Report a problem

Please do not open a public issue for a security problem. Use **Security → Report a vulnerability** on the GitHub page of this
repository; only the maintainer can read it. Say what can happen, in which version, and how to repeat it. Leave out real access
keys, email addresses and unpublished data.

## What counts

* an access key, an email address or a folder name that appears in a log, a report or a shared bundle
* a file name, sample sheet, project or downloaded file that makes the program run a command or write outside the project folder
* a download that is used although its checksum is wrong
* `--setup` or `install.sh` installing something that is not in the package lists

A wrong scientific result is not a security problem, but it is just as important: please open an issue for it.

## How the program protects you

It asks for no administrator rights, starts programs without a shell, sends nothing but the requests for the data you choose,
and compares downloads with published checksums where the provider gives them. `--setup` installs exact packages with SHA-256 checksums.
