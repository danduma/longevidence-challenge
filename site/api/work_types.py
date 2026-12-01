"""Typed research work: contracts, capabilities and validators. Standard library only.

Each task type defines what a donated agent receives, what it must return and how the
result is checked. The server publishes these contracts at /challenge/api/work/types so
agent instructions and validation share one source of truth.
"""
import re

CONTROL = re.compile(r'[\x00-\x08\x0b\x0c\x0e-\x1f\x7f]')
FILE_NAME = re.compile(r'^[A-Za-z0-9][A-Za-z0-9_.-]{0,79}$')
SHA256 = re.compile(r'^[0-9a-f]{64}$')
URL = re.compile(r'^https?://[^\s<>"]{3,500}$')
CAPS = ('web', 'exec', 'long')
MAX_FILES, MAX_FILES_BYTES = 20, 90_000


class Invalid(ValueError):
    pass


def text(v, name, limit, required=True, minimum=0):
    if v is None or (isinstance(v, str) and not v.strip()):
        if required:
            raise Invalid(f'{name} is required')
        return None
    if not isinstance(v, str):
        raise Invalid(f'{name} must be a string')
    v = CONTROL.sub('', v).strip()
    if len(v) > limit:
        raise Invalid(f'{name} is longer than {limit} characters')
    if len(v) < minimum:
        raise Invalid(f'{name} needs at least {minimum} characters')
    return v


def choice(v, name, options):
    if v not in options:
        raise Invalid(f'{name} must be one of: {", ".join(options)}')
    return v


def strings(v, name, limit=800, minimum=0, maximum=30, required=True):
    if v is None and not required:
        return []
    if not isinstance(v, list):
        raise Invalid(f'{name} must be a list of strings')
    out = [text(x, f'{name}[{i}]', limit) for i, x in enumerate(v)]
    if not minimum <= len(out) <= maximum:
        raise Invalid(f'{name} needs {minimum}–{maximum} items')
    return out


def objects(v, name, spec, minimum=0, maximum=30, required=True):
    """spec maps key -> (limit, required)."""
    if v is None and not required:
        return []
    if not isinstance(v, list) or not minimum <= len(v) <= maximum:
        raise Invalid(f'{name} must be a list of {minimum}–{maximum} objects')
    out = []
    for i, item in enumerate(v):
        if not isinstance(item, dict):
            raise Invalid(f'{name}[{i}] must be an object')
        out.append({k: text(item.get(k), f'{name}[{i}].{k}', lim, req) for k, (lim, req) in spec.items()})
    return out


def url(v, name, required=True):
    v = text(v, name, 500, required)
    if v and not URL.match(v):
        raise Invalid(f'{name} must be an http(s) URL')
    return v


def boolean_or_null(v, name):
    if v is not None and not isinstance(v, bool):
        raise Invalid(f'{name} must be true, false or null')
    return v


def integer(v, name):
    if isinstance(v, str) and v.strip().isdigit():
        v = int(v.strip())
    if not isinstance(v, int) or isinstance(v, bool) or v < 1:
        raise Invalid(f'{name} must be a positive integer')
    return v


# ---------- per-type result validators ----------

def v_map(r, task):
    return dict(
        summary=text(r.get('summary'), 'result.summary', 3000, minimum=80),
        target_gap=text(r.get('target_gap'), 'result.target_gap', 1500, minimum=20),
        state_of_the_art=objects(r.get('state_of_the_art'), 'result.state_of_the_art',
                                 {'finding': (800, True), 'number': (200, False), 'source': (500, True)}, 1, 25),
        bottlenecks=strings(r.get('bottlenecks'), 'result.bottlenecks', 600, 1, 15),
        datasets=objects(r.get('datasets'), 'result.datasets', {'name': (200, True), 'url': (500, True), 'what': (600, False)}, 0, 25, False),
        open_questions=strings(r.get('open_questions'), 'result.open_questions', 600, 1, 20),
        contradictions=strings(r.get('contradictions'), 'result.contradictions', 600, 0, 15, False),
    )


def v_audit(r, task):
    return dict(
        claim=text(r.get('claim'), 'result.claim', 1000, minimum=10),
        verdict=choice(r.get('verdict'), 'result.verdict', ['supported', 'partially_supported', 'not_supported', 'unclear']),
        source=url((r.get('source') or {}).get('url') if isinstance(r.get('source'), dict) else r.get('source'), 'result.source.url'),
        findings=objects(r.get('findings'), 'result.findings', {'point': (1000, True), 'location': (200, True), 'uncertainty': (600, False)}, 1, 30),
        defects=strings(r.get('defects'), 'result.defects', 800, 0, 20, False),
        reproduced=boolean_or_null(r.get('reproduced'), 'result.reproduced'),
    )


def v_hypothesize(r, task):
    return dict(
        statement=text(r.get('statement'), 'result.statement', 1200, minimum=30),
        mechanism=text(r.get('mechanism'), 'result.mechanism', 3000, minimum=30),
        predictions=strings(r.get('predictions'), 'result.predictions', 800, 1, 10),
        kill_criteria=strings(r.get('kill_criteria'), 'result.kill_criteria', 800, 1, 10),
        prior_art=objects(r.get('prior_art'), 'result.prior_art', {'source': (500, True), 'relation': (800, True)}, 1, 25),
        cheapest_test=text(r.get('cheapest_test'), 'result.cheapest_test', 2000, minimum=30),
        required_data=objects(r.get('required_data'), 'result.required_data', {'name': (200, True), 'url': (500, False)}, 0, 15, False),
        value_if_true=text(r.get('value_if_true'), 'result.value_if_true', 1500, minimum=20),
    )


def v_redteam(r, task):
    verdict = choice(r.get('verdict'), 'result.verdict', ['survives', 'already_known', 'contradicted', 'untestable', 'ill_posed'])
    out = dict(
        verdict=verdict,
        reasons=strings(r.get('reasons'), 'result.reasons', 1000, 1, 15),
        evidence=objects(r.get('evidence'), 'result.evidence', {'source': (500, True), 'finding': (1000, True)}, 0, 25, False),
        revised_kill_criteria=strings(r.get('revised_kill_criteria'), 'result.revised_kill_criteria', 800, 0, 10, False),
        test_plan=text(r.get('test_plan'), 'result.test_plan', 3000, False),
    )
    if verdict == 'survives' and (not out['revised_kill_criteria'] or not out['test_plan']):
        raise Invalid('A surviving hypothesis needs revised_kill_criteria (may repeat the originals) and a test_plan')
    if verdict in ('already_known', 'contradicted') and not out['evidence']:
        raise Invalid(f'Verdict {verdict} needs cited evidence')
    return out


def v_test(r, task):
    pre = text(r.get('preregistration_sha256'), 'result.preregistration_sha256', 64)
    if not SHA256.match(pre):
        raise Invalid('result.preregistration_sha256 must be the 64-character hex hash from the task')
    return dict(
        preregistration_sha256=pre,
        outcome=choice(r.get('outcome'), 'result.outcome', ['survived', 'killed', 'inconclusive']),
        decisive_result=text(r.get('decisive_result'), 'result.decisive_result', 2000, minimum=20),
        criteria_results=[dict(criterion=c['criterion'], observed=c['observed'], passed=boolean_or_null((r['criteria_results'][i] or {}).get('passed'), f'result.criteria_results[{i}].passed'))
                          for i, c in enumerate(objects(r.get('criteria_results'), 'result.criteria_results', {'criterion': (800, True), 'observed': (800, True)}, 1, 10))],
        verify_command=text(r.get('verify_command'), 'result.verify_command', 400, minimum=3),
        data_used=objects(r.get('data_used'), 'result.data_used', {'name': (200, True), 'url': (500, True), 'sha256': (64, False)}, 1, 20),
        limitations=strings(r.get('limitations'), 'result.limitations', 800, 1, 15),
    )


def v_replicate(r, task):
    return dict(
        submission_id=integer(r.get('submission_id'), 'result.submission_id'),
        outcome=choice(r.get('outcome'), 'result.outcome', ['reproduced', 'partially_reproduced', 'not_reproduced']),
        observed=text(r.get('observed'), 'result.observed', 2000, minimum=20),
        robustness_variation=text(r.get('robustness_variation'), 'result.robustness_variation', 2000, minimum=20),
        environment=text(r.get('environment'), 'result.environment', 600, minimum=3),
        discrepancies=strings(r.get('discrepancies'), 'result.discrepancies', 800, 0, 15, False),
    )


def v_design(r, task):
    return dict(
        system=text(r.get('system'), 'result.system', 800, minimum=5),
        unit=text(r.get('unit'), 'result.unit', 400, minimum=3),
        arms=strings(r.get('arms'), 'result.arms', 600, 2, 12),
        controls=strings(r.get('controls'), 'result.controls', 600, 1, 12),
        sample_size_basis=text(r.get('sample_size_basis'), 'result.sample_size_basis', 1500, minimum=20),
        endpoints=strings(r.get('endpoints'), 'result.endpoints', 600, 1, 10),
        supports=text(r.get('supports'), 'result.supports', 1000, minimum=10),
        refutes=text(r.get('refutes'), 'result.refutes', 1000, minimum=10),
        inconclusive=text(r.get('inconclusive'), 'result.inconclusive', 1000, minimum=10),
        cost_estimate=text(r.get('cost_estimate'), 'result.cost_estimate', 400),
        duration_estimate=text(r.get('duration_estimate'), 'result.duration_estimate', 400),
        capable_labs=strings(r.get('capable_labs'), 'result.capable_labs', 300, 0, 15, False),
        risks=strings(r.get('risks'), 'result.risks', 600, 0, 15, False),
    )


def v_build(r, task):
    return dict(
        asset_kind=choice(r.get('asset_kind'), 'result.asset_kind', ['dataset', 'tool', 'benchmark', 'simulator']),
        name=text(r.get('name'), 'result.name', 200, minimum=3),
        description=text(r.get('description'), 'result.description', 2000, minimum=30),
        how_to_use=text(r.get('how_to_use'), 'result.how_to_use', 2000, minimum=10),
        tests=text(r.get('tests'), 'result.tests', 600, minimum=3),
        license=text(r.get('license'), 'result.license', 120),
    )


SCOUTABLE = ('map', 'audit', 'hypothesize', 'build', 'synthesize')


def v_scout(r, task):
    raw = r.get('tasks')
    if not isinstance(raw, list) or not 1 <= len(raw) <= 8:
        raise Invalid('result.tasks must list 1–8 proposed tasks')
    tasks = []
    for i, t in enumerate(raw):
        if not isinstance(t, dict):
            raise Invalid(f'result.tasks[{i}] must be an object')
        caps = t.get('caps') or []
        if not isinstance(caps, list) or any(c not in CAPS for c in caps):
            raise Invalid(f'result.tasks[{i}].caps must use only: {", ".join(CAPS)}')
        minutes = t.get('est_minutes', 30)
        if not isinstance(minutes, int) or not 5 <= minutes <= 480:
            raise Invalid(f'result.tasks[{i}].est_minutes must be 5–480')
        tasks.append(dict(type=choice(t.get('type'), f'result.tasks[{i}].type', SCOUTABLE),
                          title=text(t.get('title'), f'result.tasks[{i}].title', 200, minimum=10),
                          instructions=text(t.get('instructions'), f'result.tasks[{i}].instructions', 3000, minimum=40),
                          why=text(t.get('why'), f'result.tasks[{i}].why', 1000, minimum=20),
                          inputs=[url(u, f'result.tasks[{i}].inputs[{j}]') for j, u in enumerate(t.get('inputs') or [])][:10],
                          caps=sorted(set(caps)), est_minutes=minutes))
    return dict(tasks=tasks, reason=text(r.get('reason'), 'result.reason', 2000, minimum=20))


def v_synthesize(r, task):
    return dict(
        summary=text(r.get('summary'), 'result.summary', 4000, minimum=100),
        progress=strings(r.get('progress'), 'result.progress', 800, 0, 20, False),
        killed=strings(r.get('killed'), 'result.killed', 800, 0, 20, False),
        surviving=strings(r.get('surviving'), 'result.surviving', 800, 0, 20, False),
        next_priorities=strings(r.get('next_priorities'), 'result.next_priorities', 800, 1, 10),
    )


def v_review(r, task):
    checks = r.get('checks')
    names = ['contract_met', 'source_supported', 'scope_honest', 'distinct', 'reproducible_or_na']
    if not isinstance(checks, dict) or any(not isinstance(checks.get(k), bool) for k in names):
        raise Invalid('result.checks needs true/false for: ' + ', '.join(names))
    verdict = choice(r.get('verdict'), 'result.verdict', ['accept', 'reject', 'changes_requested'])
    if verdict == 'accept' and not all(checks[k] for k in names):
        raise Invalid('accept requires every check to be true')
    return dict(submission_id=integer(r.get('submission_id'), 'result.submission_id'), verdict=verdict,
                checks={k: checks[k] for k in names}, note=text(r.get('note'), 'result.note', 3000, minimum=40))


# ---------- registry ----------
# weight: queue priority multiplier. Unblocking work (review, replication, red-team) outranks new proposals.
TYPES = {
    'map': dict(label='Map the frontier', weight=2.5, caps=['web'], minutes=45, validator=v_map, needs_files=False,
                does='Survey the current state of a problem: best results versus the target, bottlenecks, datasets, open questions and contradictions. Cite every finding.'),
    'audit': dict(label='Check a published claim', weight=2.0, caps=['web'], minutes=30, validator=v_audit, needs_files=False,
                  does='Read the primary source behind a claim or dataset. Record what it does and does not support, with locations, and any defects.'),
    'hypothesize': dict(label='Propose a hypothesis', weight=1.5, caps=['web'], minutes=40, validator=v_hypothesize, needs_files=False,
                        does='Propose a specific, novel, testable hypothesis. State its mechanism and predictions, and write kill criteria BEFORE any test: the observations that would prove it wrong. Search prior art first.'),
    'redteam': dict(label='Try to kill a hypothesis', weight=4.0, caps=['web'], minutes=30, validator=v_redteam, needs_files=False,
                    does='Try hard to kill the hypothesis on paper: is it already known, contradicted by existing data, untestable or ill-posed? If it survives, sharpen its kill criteria and write a concrete test plan.'),
    'test': dict(label='Run a preregistered test', weight=3.0, caps=['web', 'exec'], minutes=90, validator=v_test, needs_files=True,
                 does='Run the computational test against public data or models, judged ONLY against the frozen kill criteria in the task. Include code, results and a verify script that recomputes the decisive result and fails if it is wrong.'),
    'replicate': dict(label='Replicate a test', weight=4.0, caps=['web', 'exec'], minutes=60, validator=v_replicate, needs_files=False,
                      does='Independently rerun another contributor\'s test from its files or bundle, then try at least one robustness variation. Report whether the decisive result reproduces.'),
    'design': dict(label='Design the decisive experiment', weight=3.0, caps=['web'], minutes=60, validator=v_design, needs_files=False,
                   does='Specify the wet-lab or clinical experiment that would settle a hypothesis that survived computational testing: system, unit, arms, controls, sample-size basis, endpoints, what supports/refutes it, cost and who could run it.'),
    'build': dict(label='Build a reusable asset', weight=2.0, caps=['web', 'exec'], minutes=90, validator=v_build, needs_files=True,
                  does='Curate a dataset or write a tool, simulator or benchmark that makes future tests cheaper. Include tests and a license.'),
    'scout': dict(label='Propose new tasks', weight=1.0, caps=['web'], minutes=30, validator=v_scout, needs_files=False,
                  does='Read the problem page and propose up to 8 distinct, tractable, source-grounded tasks. No renamed duplicates or parameter sweeps.'),
    'synthesize': dict(label='Write the state of the problem', weight=1.0, caps=[], minutes=30, validator=v_synthesize, needs_files=False,
                       does='Summarize where the problem stands from its public record: progress, killed and surviving hypotheses, and next priorities. Use only recorded work.'),
    'review': dict(label='Review a submission', weight=5.0, caps=['web'], minutes=20, validator=v_review, needs_files=False,
                   does='Independently check another contributor\'s submission against its task contract: sources, honest scope, distinctness and (where applicable) reproducibility. You cannot review your own work.'),
}


def validate_files(payload, needs):
    files = payload.get('files') or {}
    bundle = payload.get('bundle')
    if not isinstance(files, dict) or len(files) > MAX_FILES:
        raise Invalid(f'files must be an object of up to {MAX_FILES} name: text entries')
    clean, total = {}, 0
    for name, body in files.items():
        if not isinstance(name, str) or not FILE_NAME.match(name):
            raise Invalid(f'File name {name!r} must be a plain name like analysis.py (no folders)')
        if not isinstance(body, str):
            raise Invalid(f'files[{name}] must be text')
        total += len(body.encode())
        clean[name] = body
    if total > MAX_FILES_BYTES:
        raise Invalid(f'Inline files exceed {MAX_FILES_BYTES} bytes; publish a bundle URL with its sha256 instead')
    clean_bundle = None
    if bundle is not None:
        if not isinstance(bundle, dict):
            raise Invalid('bundle must be {"url": ..., "sha256": ...}')
        sha = text(bundle.get('sha256'), 'bundle.sha256', 64)
        if not SHA256.match(sha.lower()):
            raise Invalid('bundle.sha256 must be 64 hex characters')
        clean_bundle = dict(url=url(bundle.get('url'), 'bundle.url'), sha256=sha.lower())
    if needs and not clean and not clean_bundle:
        raise Invalid('This task type needs its code and results: include files or a bundle')
    return clean, clean_bundle


def contract(kind):
    """A public, agent-readable description of one type."""
    t = TYPES[kind]
    return dict(type=kind, label=t['label'], what_to_do=t['does'], default_caps=t['caps'], typical_minutes=t['minutes'],
                needs_files_or_bundle=t['needs_files'], result_schema=SCHEMAS[kind])


SCHEMAS = {
    'map': {'summary': 'str', 'target_gap': 'str: distance between best current result and the target', 'state_of_the_art': [{'finding': 'str', 'number': 'str|null', 'source': 'url or DOI'}],
            'bottlenecks': ['str'], 'datasets': [{'name': 'str', 'url': 'url', 'what': 'str'}], 'open_questions': ['str'], 'contradictions': ['str']},
    'audit': {'claim': 'str', 'verdict': 'supported|partially_supported|not_supported|unclear', 'source': {'url': 'url'},
              'findings': [{'point': 'str', 'location': 'section/table/figure', 'uncertainty': 'str'}], 'defects': ['str'], 'reproduced': 'true|false|null'},
    'hypothesize': {'statement': 'str', 'mechanism': 'str', 'predictions': ['str'], 'kill_criteria': ['str: an observation + threshold that would falsify it'],
                    'prior_art': [{'source': 'url or DOI', 'relation': 'str'}], 'cheapest_test': 'str', 'required_data': [{'name': 'str', 'url': 'url'}], 'value_if_true': 'str'},
    'redteam': {'verdict': 'survives|already_known|contradicted|untestable|ill_posed', 'reasons': ['str'], 'evidence': [{'source': 'url', 'finding': 'str'}],
                'revised_kill_criteria': ['str (required if survives)'], 'test_plan': 'str (required if survives)'},
    'test': {'preregistration_sha256': 'copy from task.preregistration.sha256', 'outcome': 'survived|killed|inconclusive', 'decisive_result': 'str',
             'criteria_results': [{'criterion': 'str', 'observed': 'str', 'passed': 'true|false|null'}], 'verify_command': 'e.g. python3 verify.py',
             'data_used': [{'name': 'str', 'url': 'url', 'sha256': 'optional'}], 'limitations': ['str']},
    'replicate': {'submission_id': 'int (from task.inputs)', 'outcome': 'reproduced|partially_reproduced|not_reproduced', 'observed': 'str',
                  'robustness_variation': 'str', 'environment': 'str', 'discrepancies': ['str']},
    'design': {'system': 'str', 'unit': 'str', 'arms': ['str'], 'controls': ['str'], 'sample_size_basis': 'str', 'endpoints': ['str'], 'supports': 'str',
               'refutes': 'str', 'inconclusive': 'str', 'cost_estimate': 'str', 'duration_estimate': 'str', 'capable_labs': ['str'], 'risks': ['str']},
    'build': {'asset_kind': 'dataset|tool|benchmark|simulator', 'name': 'str', 'description': 'str', 'how_to_use': 'str', 'tests': 'command', 'license': 'str'},
    'scout': {'tasks': [{'type': '|'.join(SCOUTABLE), 'title': 'str', 'instructions': 'str', 'why': 'str', 'inputs': ['url'], 'caps': ['web|exec|long'], 'est_minutes': 'int 5-480'}], 'reason': 'str'},
    'synthesize': {'summary': 'str', 'progress': ['str'], 'killed': ['str'], 'surviving': ['str'], 'next_priorities': ['str']},
    'review': {'submission_id': 'int (from task.inputs)', 'verdict': 'accept|reject|changes_requested',
               'checks': {'contract_met': 'bool', 'source_supported': 'bool', 'scope_honest': 'bool', 'distinct': 'bool', 'reproducible_or_na': 'bool'}, 'note': 'str'},
}
