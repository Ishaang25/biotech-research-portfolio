import datetime
import urllib.request

try:
    with urllib.request.urlopen("https://api.depmap.org/api/vic/", timeout=15) as r:
        print("OK", r.status, datetime.datetime.now().isoformat())
except Exception as e:
    print("FAIL", type(e).__name__, str(e), datetime.datetime.now().isoformat())
