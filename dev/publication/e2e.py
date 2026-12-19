"""From ProtVis root: python dev/publication/e2e.py [--strict]"""
from pathlib import Path
import time,subprocess,sys,os,socket
here=Path(__file__).resolve().parent
case=here.parents[2]
env=os.environ.copy()
env.setdefault("PROTVIS_STUDY_DIR",str(case/"inputs"))
target=Path(env.get("PROTVIS_OUTPUT","publication_results.zip")).resolve()
if target.exists():
    sys.exit(f"Choose an unused PROTVIS_OUTPUT path. Already exists: {target}")
with socket.socket() as sock:
    sock.bind(('127.0.0.1',0))
    port=sock.getsockname()[1]
env["PROTVIS_PORT"]=str(port)
server=subprocess.Popen([os.getenv("RSCRIPT","Rscript"),"--vanilla",str(here/"app.R")],env=env)
try:
    for _ in range(120):
        if server.poll() is not None: raise RuntimeError("Shiny stopped before starting")
        with socket.socket() as s:
            if s.connect_ex(("127.0.0.1",port))==0:break
        time.sleep(.25)
    else: raise RuntimeError("Timed out starting Shiny")
    subprocess.run([sys.executable,str(here/"browser.py"),str(target)],env=env,check=True)
finally:
    server.terminate()
    try:server.wait(10)
    except subprocess.TimeoutExpired:server.kill()
reference=env.get("PROTVIS_REFERENCE",str(case/"reference"/"Supplemental_Tables_final.xlsx"))
sys.exit(subprocess.call([sys.executable,str(here/"check.py"),str(target),reference,*sys.argv[1:]]))
