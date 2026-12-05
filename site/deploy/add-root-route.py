"""Redirect the public roots to /challenge/ and serve its icons at the domain root."""
from pathlib import Path
import datetime, subprocess

config = Path('/etc/caddy/Caddyfile')
text = config.read_text()
root_redirect = '''\t@longevidenceRoot {
\t\thost longevidence.org www.longevidence.org
\t\tpath /
\t}
\thandle @longevidenceRoot {
\t\theader Cache-Control "no-store"
\t\tredir https://longevidence.org/challenge{uri} 302
\t}
'''
icon_matcher = '''\t@longevidenceIcons {
\t\thost longevidence.org www.longevidence.org
\t\tpath /favicon.ico /favicon.svg /apple-touch-icon.png
\t}
'''
https_icons = '''\thandle @longevidenceIcons {
\t\troot * /opt/longevidence-challenge
\t\theader X-Content-Type-Options nosniff
\t\trewrite * /challenge/assets{path}
\t\tfile_server
\t}
'''
http_icons = '''\thandle @longevidenceIcons {
\t\tredir https://longevidence.org{uri} 302
\t}
'''
legacy_http_fallback = '\tredir https://longevipedia.net{uri} permanent'
fallback = f'\thandle {{\n\t{legacy_http_fallback}\n\t}}'


def update_site(text, address, old_fallback, routes, old_matcher):
    start = text.index('\n' + address)
    end = text.index('\n}', start)
    block = text[start:end]
    if block.endswith(routes + fallback):
        return text
    if not block.endswith('\n' + old_fallback):
        raise SystemExit(f'Expected fallback changed for {address}.')
    if '\n' + old_matcher in block:
        block = block[:block.index('\n' + old_matcher)] + '\n' + old_fallback
    return text[:start] + block[:-len(old_fallback)] + routes + fallback + text[end:]


new = update_site(
    text, 'longevidence.org:443, www.longevidence.org:443', fallback,
    root_redirect + icon_matcher + https_icons, '\t@longevidenceRoot {',
)
new = update_site(
    new, 'http://longevidence.org, http://www.longevidence.org', legacy_http_fallback,
    root_redirect + icon_matcher + http_icons, '\t@longevidenceRootHttp {',
)
if new == text:
    print('Challenge root and icon routes already present.')
    raise SystemExit(0)

backup = config.with_name('Caddyfile.backup-root-' + datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%SZ'))
backup.write_text(text); backup.chmod(0o600)
config.write_text(new)
check = subprocess.run(['caddy', 'validate', '--config', str(config), '--adapter', 'caddyfile'], capture_output=True, text=True)
if check.returncode:
    config.write_text(text); print(check.stderr[-2000:]); raise SystemExit('Validation failed; original config restored.')
action = 'restart' if '\tadmin off' in text else 'reload'
run = subprocess.run(['systemctl', action, 'caddy'], capture_output=True, text=True)
if run.returncode:
    config.write_text(text); subprocess.run(['systemctl', action, 'caddy'], check=True)
    raise SystemExit('Activation failed; original config restored and reactivated.')
print('Caddy validated and activated using', action, 'Backup:', backup)
