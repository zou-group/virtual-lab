"""Run the complete meeting function with isolated dependencies; no SDK/model/network.

This source harness does not qualify actual package imports or Ollama behavior.
"""
import ast
import time
import unittest
from pathlib import Path
from types import SimpleNamespace as NS

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'src/virtual_lab/run_meeting.py'

class Client:
    def __init__(self, tool=False):
        self.calls = []
        self.tool = tool
        self.chat = NS(completions=NS(create=self.create))

    def create(self, **kwargs):
        self.calls.append(kwargs)
        calls = [NS(model_dump=lambda: {})] if self.tool and len(self.calls) == 1 else None
        return NS(choices=[NS(message=NS(content='response', tool_calls=calls))])

def load(default_client):
    default_critic = NS(title='default critic', model='default-openai-model', message={})
    saved, prompts = [], []
    ns = dict(time=time, CONSISTENT_TEMPERATURE=0.2, SCIENTIFIC_CRITIC=default_critic,
              OpenAI=lambda: default_client, NOT_GIVEN=object(), PUBMED_TOOL_DESCRIPTION={},
              ChatCompletionToolParam=lambda **kw: kw, trange=lambda n, **kw: range(n),
              tqdm=lambda items, **kw: items, count_tokens=lambda s: len(s),
              count_discussion_tokens=lambda **kw: {}, print_cost_and_time=lambda **kw: None,
              save_meeting=lambda **kw: saved.append(kw), get_summary=lambda discussion: discussion[-1]['message'],
              run_tools=lambda **kw: (['tool output'], [{'role': 'tool', 'content': 'tool output'}]))
    tree = ast.parse(SOURCE.read_text())
    for n in tree.body:
        if isinstance(n, ast.ImportFrom) and n.module == 'virtual_lab.prompts':
            for item in n.names:
                if item.name != 'SCIENTIFIC_CRITIC':
                    def prompt(_name=item.name, **kwargs):
                        prompts.append((_name, kwargs))
                        return _name
                    ns[item.name] = prompt
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == 'run_meeting')
    module = ast.Module(body=[ast.ImportFrom(module='__future__', names=[ast.alias(name='annotations')], level=0), fn], type_ignores=[])
    ast.fix_missing_locations(module)
    exec(compile(module, str(SOURCE), 'exec'), ns)
    return ns['run_meeting'], default_critic, saved, prompts

class Routing(unittest.TestCase):
    def run_individual(self, fn, **kw):
        try:
            return fn('individual', 'agenda', Path('/unused'),
                      team_member=NS(title='researcher', model='local-main', message={}), **kw)
        except TypeError as error:
            self.fail('Meeting cannot accept explicit backend configuration: ' + str(error))

    def test_default_client_and_critic_preserved(self):
        default = Client()
        fn, critic, saved, prompts = load(default)
        self.run_individual(fn, num_rounds=1)
        self.assertEqual([c['model'] for c in default.calls], ['local-main', critic.model, 'local-main'])
        self.assertEqual(len(saved), 1)

    def test_explicit_client_and_critic_route_all_rounds(self):
        default, local = Client(), Client()
        fn, _, saved, prompts = load(default)
        critic = NS(title='local critic', model='local-critic', message={})
        self.assertEqual(self.run_individual(fn, client=local, critic=critic, num_rounds=1,
                                            return_summary=True), 'response')
        self.assertEqual(default.calls, [])
        self.assertEqual([c['model'] for c in local.calls], ['local-main', 'local-critic', 'local-main'])
        self.assertTrue(all(p['critic'] is critic for _, p in prompts if 'critic' in p))
        self.assertEqual(len(saved), 1)

    def test_tool_followup_uses_same_explicit_client(self):
        default, local = Client(), Client(tool=True)
        fn, _, saved, _ = load(default)
        self.run_individual(fn, client=local, pubmed_search=True)
        self.assertEqual(default.calls, [])
        self.assertEqual(len(local.calls), 2)
        self.assertEqual(local.calls[1]['messages'][-1]['role'], 'tool')
        self.assertEqual(len(saved), 1)

    def test_same_individual_agent_and_critic_rejected_before_calls(self):
        client = Client()
        fn, _, _, _ = load(client)
        member = NS(title='same', model='local', message={})
        with self.assertRaisesRegex(ValueError, 'separate'):
            fn('individual', 'agenda', Path('/unused'), team_member=member, critic=member)
        self.assertEqual(client.calls, [])

    def test_team_routes_to_explicit_client_without_critic(self):
        class Member:
            def __init__(self, model):
                self.model = model
                self.title = model
                self.message = {}
        default, local = Client(), Client()
        fn, _, saved, _ = load(default)
        lead, member = Member('lead'), Member('member')
        fn('team', 'agenda', Path('/unused'), team_lead=lead, team_members=(member,),
           client=local, critic=NS(model='unused'), num_rounds=1)
        self.assertEqual(default.calls, [])
        self.assertEqual([c['model'] for c in local.calls], ['lead', 'member', 'lead'])
        self.assertEqual(len(saved), 1)

if __name__ == '__main__':
    unittest.main()
