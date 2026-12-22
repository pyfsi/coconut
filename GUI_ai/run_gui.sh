#!/bin/bash
# run_gui.sh: start the CoCoNuT AWEsim GUI (Panel) and open it in your browser.
#
#   GUI_ai/run_gui.sh [port]          (default port 5007; the mshGen GUI uses 5006)
#
# The server listens on this machine only (127.0.0.1). In VS Code Remote, the port is forwarded automatically (see the
# PORTS tab); open http://localhost:<port>/app in your local browser. The login asks for your user name and a password,
# stored in GUI_ai/.private/users.json (made on the first start, readable only by you, not in git), so other users of this
# machine cannot use your GUI. They are printed at every start. To change the password, edit or delete that file.
cd "$(dirname "$0")" || exit
PORT=${1:-5007}

type module > /dev/null 2>&1 || source /etc/profile.d/modules.sh
module purge
module load Anaconda3-python/2023.09-0
export MPLBACKEND=Agg

PRIVATE="$PWD/.private"
PASSFILE="$PRIVATE/users.json"
mkdir -p "$PRIVATE" && chmod 700 "$PRIVATE"
if [ ! -s "$PASSFILE" ]; then
    ( umask 077; python -c "import json, os, secrets; print(json.dumps({os.environ['USER']: secrets.token_urlsafe(12)}))" > "$PASSFILE" )
fi
chmod 600 "$PASSFILE"
# in the environment, not as an argument: other users can read arguments with ps
export BOKEH_COOKIE_SECRET
BOKEH_COOKIE_SECRET=$(python -c "import secrets; print(secrets.token_urlsafe(32))")

echo "CoCoNuT AWEsim GUI: http://localhost:$PORT/app"
python - "$PASSFILE" <<'LOGIN'
import json, sys
for user, password in json.load(open(sys.argv[1])).items():
    print("Login: user name {}, password {}".format(user, password))
print("(stored in {})".format(sys.argv[1]))
LOGIN
exec panel serve app.py source.py --index app --port "$PORT" --address 127.0.0.1 \
    --allow-websocket-origin "localhost:$PORT" --allow-websocket-origin "127.0.0.1:$PORT" \
    --basic-auth "$PASSFILE"
