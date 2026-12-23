"""Select redundant work only; never supply a qualification result."""
import os
import re
import subprocess


def git(*args):
    return subprocess.check_output(['git', *args], stderr=subprocess.PIPE)


def prose_only(base, head):
    # Compare the real merge tree to the base. A rename from outside the list
    # is also a deletion. Never assume that all of docs/ is non-executable:
    # it contains reference models and even compile-time includes.
    raw = git('diff', '--raw', '--no-renames', '-z', base, head, '--')
    if not raw:
        return False
    entries = iter(raw.removesuffix(b'\0').split(b'\0'))
    for record in entries:
        path = next(entries)
        old, new = record.removeprefix(b':').split()[:2]
        if {old, new} - {b'000000', b'100644'}:
            return False
        # Shipped verbatim as SIMULATION.md, not a project note.
        if path == b'docs/capabilities/desktop-native-simulation-companion.md':
            return False
        if not re.fullmatch(rb'docs/(STATUS|(?:capabilities|blockers|plans)/[A-Za-z0-9._-]+)\.md', path):
            return False
    return True


def already_marked(head):
    # The privileged mark job creates a lightweight tag, never an alias.
    tag = f'refs/tags/qualified/{head}'
    matches = git('for-each-ref', '--format=%(refname) %(objectname)', tag).decode().splitlines()
    for row in matches:
        name, target = row.split()
        if name == tag:
            if target != head:
                raise ValueError('inconsistent qualification tag')
            return True
    return False


def scope(event, ref, sha, base):
    if sha != git('rev-parse', 'HEAD').decode().strip():
        raise ValueError('wrong checkout')
    if event == 'pull_request':
        if not re.fullmatch(r'[0-9a-f]{40}', base):
            raise ValueError('missing or invalid PR base')
        git('merge-base', '--is-ancestor', base, sha)
        return 'prose' if prose_only(base, sha) else 'integration'
    if event == 'schedule' and ref == 'refs/heads/main' and already_marked(sha):
        return 'marked'
    return 'full'


if __name__ == '__main__':
    print(scope(os.environ['GITHUB_EVENT_NAME'], os.environ['GITHUB_REF'],
                os.environ['GITHUB_SHA'], os.environ.get('PR_BASE', '')))
