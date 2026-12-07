# Security Policy

## Supported versions

Security fixes are currently handled on the default branch. Formal release support periods have not yet been established.

## Reporting a vulnerability

Please do not publish credentials, API keys, private datasets, exploit details, or sensitive personal information in a public issue.

If GitHub's private vulnerability reporting is enabled for this repository, use the **Security** tab and choose **Report a vulnerability**. Otherwise, contact the repository owner through the contact options on the [GitHub profile](https://github.com/Eslin1404).

When reporting, include a brief description, affected component, impact, and safe reproduction steps. Do not attach real user data or secrets.

## Secret handling

- Never commit real `.env` files, API keys, tokens, passwords, or webhook secrets.
- Use `.env.example` only for placeholder values.
- Rotate any credential that may have been exposed.
- Keep research and user data local unless there is an explicit, reviewed reason to publish it.
