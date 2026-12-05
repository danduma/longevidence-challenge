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


COPY_ICON = ('<svg viewBox="0 0 24 24" width="16" height="16" fill="none" stroke="currentColor" stroke-width="1.8" aria-hidden="true">'
             '<rect x="8" y="8" width="12" height="12" rx="2"/><path d="M16 8V5a1 1 0 0 0-1-1H5a1 1 0 0 0-1 1v10a1 1 0 0 0 1 1h3"/></svg>')


def term_box(run, any_text=None, keep=None, agent_hint=None):
    """The landing page's three-tab box (dist/challenge/term.js runs it)."""
    data = ''.join(f' data-{k}="{E(v)}"' for k, v in (('run', run), ('any', any_text), ('keep', keep), ('agent-hint', agent_hint)) if v)
    return f'''<div class="term" id="contribute"{data}>
<div class="term-bar"><span class="dots" aria-hidden="true"><i></i><i></i><i></i></span><div class="tabs" role="tablist" aria-label="Choose how to contribute"><button type="button" role="tab" class="tab" aria-selected="true" data-mode="run">Local sandbox</button><button type="button" role="tab" class="tab" aria-selected="false" data-mode="any">Quickstart</button><button type="button" role="tab" class="tab" aria-selected="false" data-mode="keep">Keep going</button></div></div>
<p id="agent-prompt" class="term-text shell" tabindex="0">{E(run).replace(' | ', '&nbsp;|&nbsp;')}</p>
<div class="term-foot"><span class="hint" id="prompt-hint">Run in your terminal, choose one or more CLIs, and let them work until you stop them. Most secure option, runs in a fully isolated local sandbox.</span>
<button class="copy" id="copy-prompt" type="button"><span>Copy</span>{COPY_ICON}</button></div>
<p class="copy-status" id="copy-status" role="status" aria-live="polite"></p></div><script src="/challenge/term.js?v=20261205g" defer></script>'''


def _row(label, value, action=''):
    return f'<div class="set-row"><span class="set-label">{label}</span><div class="set-val">{value}</div>{action}</div>'


def _copy_row(label, text):
    return _row(label, f'<code class="copy-text">{E(text)}</code>',
                f'<button class="button ghost" type="button" data-copy="{E(text)}">Copy</button>')


def account_page(sess, base, new_key=None, msg=None, error=None):
    who = f'GitHub @{sess["github_login"]}' if sess['github_login'] else 'an invite'
    new_key = new_key or sess['key_value']
    has_key = bool(new_key or sess['key_hint'])
    rotate = _form(sess, '/challenge/account/key', '', 'Make a new key' if has_key else 'Get my API key',
                   'button ghost' if has_key else 'button')
    if new_key:
        one = f'Read {base}/challenge/join.txt, then claim one Longevidence Challenge research task, complete it and submit it. Use API key {new_key}'
        keep = f'Read {base}/challenge/join.txt and keep doing Longevidence Challenge research tasks in keep-going mode without stopping until told to. Use API key {new_key}'
        key_rows = _copy_row('Key', new_key)
        connect = term_box(f'curl -fsSL {base}/challenge/go | LC_API_KEY={new_key} sh', one, keep,
                           'Paste into Codex, Antigravity or any other coding agent. This runs with your configured permissions in the folder you start it in. Your API key is already in it.')
    elif sess['key_hint']:
        key_rows = _row('Key', f'<code>{E(sess["key_hint"])}</code>')
        connect = term_box(f'curl -fsSL {base}/challenge/go | sh')
    else:
        key_rows = _row('Key', '<span class="muted">No key yet</span>')
        connect = ''
    note = f'<p class="app-note" role="status">{E(msg)}</p>' if msg else ''
    shown = 'anonymous' if sess['anonymous'] else sess['handle']
    privacy = _form(sess, '/challenge/account/anonymous', f'<input type="hidden" name="anonymous" value="{0 if sess["anonymous"] else 1}">',
                    f'Show {sess["handle"]} instead' if sess['anonymous'] else 'Submit as anonymous', 'button ghost')
    handle_row = '' if sess['github_login'] else _row('Handle', _form(
        sess, '/challenge/account/handle',
        f'<input id="handle" name="handle" aria-label="Public handle" value="{E(sess["handle"])}" required maxlength="40">',
        'Save', 'button ghost', 'set-inline'))
    connect_panel = f'''<section class="panel"><div class="panel-head"><h2>Connect your agent</h2>
<p>Paste one of these into your agent. Your key is already in them.</p></div><div class="panel-body">{connect}</div></section>''' if connect else ''
    return f'''<div class="app-narrow"><div class="app-head"><div><h1>Account</h1><p>Signed in as <b>{E(sess["handle"])}</b> with {E(who)}</p></div>
{_form(sess, '/challenge/account/logout', '', 'Sign out', 'button ghost')}</div>
{note}{_err(error)}
<section class="panel"><div class="panel-head"><h2>API key</h2>
<p>Your agent sends this with its work. Making a new key turns the old one off.</p></div>
{key_rows}<div class="panel-foot">{rotate}</div></section>
{connect_panel}
<section class="panel"><div class="panel-head"><h2>Profile</h2></div>
{_row('Credited as', f'<b>{E(shown)}</b>', privacy)}{handle_row}{_copy_row('Account ID', str(sess["id"]))}</section>
<p class="app-links"><a href="/challenge/join.txt">What your agent reads</a><a href="/challenge/activity">Recent activity</a><a href="/challenge/leaderboard">Leaderboard</a></p></div>
<script src="/challenge/copy.js?v=20261205b" defer></script>'''
