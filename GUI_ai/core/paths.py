'''
paths.py: folders of the repository and of a case

cases/<case>/ holds case.json, PRE/, SIM0/, SIM_<description>/ and POST/. The environment variable COCONUT_GUI_CASES
selects another folder with cases (used by the tests, so they never write in cases/).
'''
import os
import re

GUI = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = os.path.dirname(GUI)                         # the coconut repository; "import coconut" needs its parent folder
CASES = os.environ.get("COCONUT_GUI_CASES") or os.path.join(REPO, "cases")

NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")    # case names and run descriptions: safe in paths and Fluent journals


def list_cases():
    if not os.path.isdir(CASES):
        return []
    return sorted(d for d in os.listdir(CASES) if os.path.isdir(os.path.join(CASES, d)) and not d.startswith("."))


def valid_name(name):
    return bool(NAME.fullmatch(name or "")) and ".." not in name


class Folders:
    '''The folders of one case.'''

    def __init__(self, name):
        if not valid_name(name):
            raise ValueError("Use letters, digits, _ - and . only: " + repr(name))
        self.name = name
        self.root = os.path.join(CASES, name)
        self.case_json = os.path.join(self.root, "case.json")
        self.pre_cfd = os.path.join(self.root, "PRE", "CFD")
        self.pre_csm = os.path.join(self.root, "PRE", "CSM")
        self.sim0 = os.path.join(self.root, "SIM0")
        self.sim0_cfd = os.path.join(self.sim0, "CFD")
        self.sim0_csm = os.path.join(self.sim0, "CSM")
        self.post = os.path.join(self.root, "POST")

    def make(self):
        for d in (self.pre_cfd, self.pre_csm, self.sim0_cfd, self.sim0_csm, self.post):
            os.makedirs(d, exist_ok=True)

    def runs(self):
        '''Names of the run folders SIM_<description>, newest first.'''
        if not os.path.isdir(self.root):
            return []
        runs = [d for d in os.listdir(self.root) if d.startswith("SIM_") and os.path.isdir(os.path.join(self.root, d))]
        return sorted(runs, key=lambda d: os.path.getmtime(os.path.join(self.root, d)), reverse=True)

    def run(self, name):
        return os.path.join(self.root, name)
