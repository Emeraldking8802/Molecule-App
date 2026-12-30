"""UTF-8 JSON Lines on binary pipes, independent of the Windows console code page."""
import json
import sys
import traceback

from . import PROTOCOL_VERSION
from .errors import ChemistryError
from .service import dispatch


def reply(request) -> dict:
    rid = request.get("id") if isinstance(request, dict) else None
    base = {"v": PROTOCOL_VERSION, "id": rid if isinstance(rid, str) and len(rid) <= 128 else None}
    try:
        if not base["id"]:
            raise ChemistryError("INVALID_REQUEST", "Give a request ID between 1 and 128 characters.")
        if type(request.get("v")) is not int or request["v"] != PROTOCOL_VERSION:
            raise ChemistryError("UNSUPPORTED_PROTOCOL", "Update the desktop application and chemistry engine together.")
        command = request.get("command")
        if not isinstance(command, str) or not isinstance(request.get("payload", {}), dict):
            raise ChemistryError("INVALID_REQUEST", "Use a command name and a JSON object.")
        return {**base, "ok": True, "data": dispatch(command, request.get("payload", {}))}
    except ChemistryError as exc:
        return {**base, "ok": False, "error": exc.as_dict()}
    except Exception:
        traceback.print_exc(file=sys.stderr)
        return {**base, "ok": False, "error": {"code": "INTERNAL_ERROR",
                "message": "The chemistry engine could not complete that request."}}


def serve():
    stdin = sys.stdin.buffer
    stdout = sys.stdout.buffer
    if sys.stderr is not None and hasattr(sys.stderr, "reconfigure"):
        sys.stderr.reconfigure(encoding="utf-8", errors="replace")
    while line := stdin.readline():
        try:
            request = json.loads(line.decode("utf-8"))
            result = reply(request)
            wire = json.dumps(result, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode("utf-8")
        except (ValueError, RecursionError):
            wire = b'{"v":1,"id":null,"ok":false,"error":{"code":"INVALID_JSON","message":"Invalid UTF-8 JSON."}}'
        stdout.write(wire + b"\n")
        stdout.flush()


if __name__ == "__main__":
    serve()
