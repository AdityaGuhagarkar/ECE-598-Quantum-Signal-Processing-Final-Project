# GitHub destination and initial push

Destination:
[`AdityaGuhagarkar/ECE-598-Quantum-Signal-Processing-Final-Project`](https://github.com/AdityaGuhagarkar/ECE-598-Quantum-Signal-Processing-Final-Project).

On December 13, 2026, GitHub's public API listed this first when sorting
your public repositories by creation time. It was created at 19:54:25 UTC
(2:54:25 p.m. Eastern), and its branches endpoint returned an empty list.
Private repositories were not accessible through this unauthenticated check.

The local repository is prepared on branch `main`, with `origin` pointing
to the destination above.

## Commit and push

Run these commands from the project folder:

```bash
cd /Users/adityaguhagarkar/Downloads/ECE-598-Petz-QSVT-main
git status --short
git add .
git diff --cached --stat
git commit -m "Organize Petz and QSVT final project"
git push -u origin main
```

If Git requests an author identity, configure it for this repository with
your preferred name and GitHub-verified or GitHub-provided no-reply email,
then repeat the commit:

```bash
git config user.name "YOUR NAME"
git config user.email "YOUR GITHUB EMAIL"
```

For HTTPS authentication, use your existing Git credential manager or a
GitHub personal access token when prompted. GitHub account passwords do
not authenticate Git pushes. Never put a token in a remote URL or file.

If the destination gains a commit before your push and Git rejects it,
inspect `git fetch origin` and `git log --all --oneline --graph` before
integrating that history. Do not force-push over it.

## Manual initialization, if using a fresh copy without .git

```bash
git init -b main
git remote add origin https://github.com/AdityaGuhagarkar/ECE-598-Quantum-Signal-Processing-Final-Project.git
```

Then use the commit-and-push commands above.
