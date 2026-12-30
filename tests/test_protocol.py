"""Exercise UTF-8 over two pipes as in the desktop bridge. No text transcoding."""
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest


def request(key, command, **payload):
    return {"v": 1, "id": key, "command": command, "payload": payload}


CASES = [request("lookup", "generate_2d", input=s, input_kind="auto")
         for s in ("water", "O2", "CO", "CCO", "C6H12O6", "CO₂")]
CASES.append(request("roundtrip-⚠-×-→", "health"))


@pytest.mark.parametrize("engine", ["source", "packaged"])
@pytest.mark.parametrize("first", CASES, ids=["water", "O2", "CO", "CCO", "glucose",
                                                "CO2-subscript", "unicode-echo"])
def test_P1_complete_reply_then_health(first, engine):
    if engine == "packaged":
        helper = os.environ.get("MW_TEST_SIDECAR")
        if not helper:
            pytest.skip("Pass a copy of the Windows chemistry helper to run these checks")
        command = [helper]
        cwd = Path(helper).resolve().parent.parent
    else:
        command = [sys.executable, "-B", "-u", "-m", "chemistry.protocol"]
        cwd = Path.cwd()

    batch = [first, request("after", "health")]
    wire = "".join(json.dumps(req, ensure_ascii=False) + "\n" for req in batch).encode("utf-8")
    proc = subprocess.run(command, input=wire, capture_output=True, timeout=45, cwd=cwd,
                          env={**os.environ, "PYTHONUTF8": "1", "PYTHONDONTWRITEBYTECODE": "1"},
                          creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    if proc.returncode:
        lines = proc.stderr.decode("utf-8", errors="replace").splitlines()
        cause = next((s for s in lines if "Unicode" in s), lines[-1] if lines else "no stderr")
        pytest.fail(f"Helper exited {proc.returncode} before health reply. {cause}", pytrace=False)

    replies = [json.loads(line.decode("utf-8")) for line in proc.stdout.splitlines()]
    assert [r["id"] for r in replies] == [r["id"] for r in batch]
    assert all(r["v"] == 1 and type(r["ok"]) is bool for r in replies)
    response, health = replies
    # A deliberate rejection is a valid transport reply. Identity is tested separately.
    if not response["ok"]:
        assert first["command"] != "health" and first["payload"]["input"] != "water"
        assert response["error"]["code"] and response["error"]["code"] != "INTERNAL_ERROR"
        assert response["error"]["message"]
    else:
        assert isinstance(response["data"], dict)
    assert health["ok"] and health["data"]["status"] == "ok"
