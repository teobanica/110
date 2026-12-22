"""Run all interval checks. No external data files are needed."""

from body import check_body
from low import lowrun
from bracket import check_location
from background import check_background
from peak import check_peak
from corrections import main as check_corrections

if __name__ == "__main__":
    check_body()
    lowrun()
    check_location()
    check_background()
    check_peak()
    check_corrections()
    print("All interval checks passed.")
