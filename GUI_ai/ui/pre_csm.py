'''pre_csm.py: PRE - CSM: a check of the files of the structure; making it in the GUI is a later milestone.'''
import os

from core import links
from ui.common import alert, heading, md, size, table


class PreCsm:
    title = "PRE \u2013 CSM"
    intro = "The structure: bring your own Abaqus input file."

    def __init__(self, app):
        self.app = app

    def load(self):
        pass

    def poll(self):
        pass

    def view(self):
        out = [alert("**The structure cannot be made in the GUI yet** (milestone M5 of `PLAN.md`). Put an Abaqus input file "
                     "(`.inp`) in `PRE/CSM/` and copy it to `SIM0/CSM/` yourself.", "warning")]
        for name, folder in (("PRE/CSM", self.app.case.folders.pre_csm), ("SIM0/CSM", self.app.case.folders.sim0_csm)):
            files = sorted(os.listdir(folder)) if os.path.isdir(folder) else []
            files = [f for f in files if os.path.isfile(os.path.join(folder, f))]
            out.append(heading(name))
            out.append(table([{"file": f, "size": size(os.path.getsize(os.path.join(folder, f)))} for f in files])
                       if files else md("Empty."))
        out.append(md("The surfaces and node sets in the input file must match `parameters.json`: {} \u00b7 {}".format(
            links.markdown("abaqus-case"), links.markdown("abaqus"))))
        return out
