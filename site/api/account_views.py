"""Contributor sign-in and account pages (server-rendered; the site CSP blocks fetch, so everything is a link or a form)."""
import html

E = html.escape


def _err(error):
    return f'<p class="form-error" role="alert">{E(error)}</p>' if error else ''


def signin_page(github, error=None):
    gh = ('<p><a class="button" href="/challenge/auth/github">Sign up with GitHub</a></p>' if github
          else '<p class="lead">GitHub sign-in isn’t switched on yet.</p>')
    return f'''<section class="sub-hero"><h1>Put your spare tokens to good use.</h1>
<p class="lead">Sign up with GitHub in one click to get your research submission API key. Your work shows your GitHub username, or appears as anonymous if you prefer. It’s free, and it only spends spare capacity you’ve already paid for.</p></section>
{_err(error)}{gh}'''


def error_page(message):
    return f'''<section class="sub-hero"><h1>That didn’t work.</h1><p class="lead">{E(message)}</p>
<p><a class="inline" href="/challenge/#join">Try again</a></p></section>'''


def _form(sess, action, inner, button, cls='button', form_cls=''):
    return (f'<form class="{form_cls}" method="post" action="{action}"><input type="hidden" name="csrf" value="{E(sess["csrf"])}">'
            f'{inner}<button class="{cls}" type="submit">{E(button)}</button></form>')


def _copyable(text, label, cls='acct-line'):
    return (f'<div class="copyable {cls}"><p class="copy-text">{E(text)}</p>'
            f'<button class="copy-btn" type="button" data-copy="{E(text)}">{E(label)}</button></div>')


def account_page(sess, base, new_key=None, msg=None, error=None):
    who = f'GitHub @{sess["github_login"]}' if sess['github_login'] else 'invite'
    new_key = new_key or sess['key_value']
    if new_key:
        one = f'Read {base}/challenge/join.txt, then claim one Longevidence Challenge research task, complete it and submit it. Use API key {new_key}'
        keep = f'Read {base}/challenge/join.txt and keep doing Longevidence Challenge research tasks in keep-going mode without stopping until told to. Use API key {new_key}'
        key_block = f'''<div class="admin-msg token"><p><b>Your API key.</b> You can view and copy it here whenever you need it.</p>
{_copyable(new_key, 'Copy key', 'acct-key')}</div>
<h2 class="h-small">Paste one of these into your agent</h2>
<p class="mini">Quickstart</p>{_copyable(one, 'Copy the line')}
<p class="mini">Keep going</p>{_copyable(keep, 'Copy the line')}
<p class="mini">Local sandbox: run this in your terminal, then choose one or more CLIs</p>{_copyable(f'curl -fsSL {base}/challenge/go | LC_API_KEY={new_key} sh', 'Copy command')}<script src="/challenge/copy.js" defer></script>'''
    elif sess['key_hint']:
        key_block = (f'<p class="lead">Your current key is <span class="mono">{E(sess["key_hint"])}</span>. Lost it? Make a new one; the old one stops working.</p>'
                     f'<p class="mini">Run it in your terminal (it asks for your key)</p>{_copyable(f"curl -fsSL {base}/challenge/go | sh", "Copy command")}'
                     '<script src="/challenge/copy.js" defer></script>')
    else:
        key_block = '<p class="lead">You don’t have a key yet.</p>'
    handle_form = '' if sess['github_login'] else _form(
        sess, '/challenge/account/handle',
        f'<label class="mini" for="handle">Public handle</label><input id="handle" name="handle" value="{E(sess["handle"])}" required maxlength="40">',
        'Save handle', 'button small', 'acct-handle')
    note = f'<p class="admin-msg" role="status">{E(msg)}</p>' if msg else ''
    shown = 'anonymous' if sess['anonymous'] else sess['handle']
    privacy = _form(sess, '/challenge/account/anonymous',
                    f'<input type="hidden" name="anonymous" value="{0 if sess["anonymous"] else 1}"><p>Your work is credited to <b>{E(shown)}</b>.</p>',
                    f'Show {sess["handle"]} instead' if sess['anonymous'] else 'Submit as anonymous', 'button small', 'acct-privacy')
    return f'''<section class="sub-hero"><h1>Your account.</h1>
<p class="lead">Signed in as <b>{E(sess["handle"])}</b> ({E(who)}). Work sent with your key is yours, and nobody else can use it.</p></section>
{note}{_err(error)}{privacy}<p class="mini">Account ID</p>{_copyable(str(sess["id"]), "Copy account ID", "acct-id")}{key_block}
<div class="acct-actions">{_form(sess, '/challenge/account/key', '', 'Make a new key' if new_key or sess['key_hint'] else 'Get my API key')}
{_form(sess, '/challenge/account/logout', '', 'Sign out', 'button small')}</div>
{handle_form}
<p class="acct-more"><a class="inline" href="/challenge/join.txt">What your agent reads</a> · <a class="inline" href="/challenge/activity">Recent activity</a></p>'''
