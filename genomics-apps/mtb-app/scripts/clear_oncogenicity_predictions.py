"""Delete the oncogenicity predictions the MTB app has stored on the clinical FHIR server.

The app stores each computed prediction in the patient's clinical record and reuses it, so the predictor is
called only when nothing is stored. Stored predictions never expire. Run this by hand when you want them
recomputed against current knowledge: after a predictor release, a refresh of its knowledge files, or
whenever its live sources (VEP, ClinVar and others) may have changed. Each prediction is then recomputed the
next time someone views it.

Run from the mtb-app folder:
    python scripts/clear_oncogenicity_predictions.py --dry-run      # list what would be deleted
    python scripts/clear_oncogenicity_predictions.py --mrn L2345    # one patient
    python scripts/clear_oncogenicity_predictions.py                # every patient

Asks for confirmation before deleting. Uses only the Python standard library.
"""

import argparse
import json
import re
import sys
import urllib.error
import urllib.parse
import urllib.request

FHIR_BASE_URL = "https://hapi.fhir.org/baseR4"
CODE_SYSTEM = "https://oncogenicity-predictor.example/fhir/CodeSystem/temp-codes"
CODE = "oncogenicity-prediction"
SUBMITTED_VARIANT_URL = "https://oncogenicity-predictor.example/fhir/StructureDefinition/submitted-variant"
TUMOR_TYPE_URL = "http://elimu.io/fhir/StructureDefinition/oncogenicity-tumor-type"
# The app's ids: mtb-<mrn in lower case>-onco-<16 hex characters>
ID_PATTERN = re.compile(r"^mtb-(.+)-onco-[0-9a-f]{16}$")


def request_json(url, method="GET"):
    request = urllib.request.Request(url, method=method, headers={"Accept": "application/fhir+json"})
    with urllib.request.urlopen(request, timeout=60) as response:
        body = response.read()
    return json.loads(body) if body else None


def find_stored_predictions():
    """Every Observation with the prediction code, following the search's pages."""
    query = urllib.parse.urlencode({"code": f"{CODE_SYSTEM}|{CODE}", "_count": "200"})
    url = f"{FHIR_BASE_URL}/Observation?{query}"
    found = []
    while url:
        bundle = request_json(url)
        found.extend(entry["resource"] for entry in bundle.get("entry", []) if "resource" in entry)
        url = next((link["url"] for link in bundle.get("link", []) if link.get("relation") == "next"), None)
    return found


def is_stored_prediction(resource):
    """Checked again for each match, so nothing but the app's stored predictions is ever deleted."""
    has_code = any(
        coding.get("system") == CODE_SYSTEM and coding.get("code") == CODE
        for coding in resource.get("code", {}).get("coding", [])
    )
    return resource.get("resourceType") == "Observation" and has_code and ID_PATTERN.match(resource.get("id", ""))


def extension_value(resource, url):
    return next((ext.get("valueString") for ext in resource.get("extension", []) if ext.get("url") == url), None)


def describe(resource):
    variant = extension_value(resource, SUBMITTED_VARIANT_URL) or "?"
    tumor_type = extension_value(resource, TUMOR_TYPE_URL) or "no tumor type"
    return f"{resource['id']}  {variant}  ({tumor_type}), issued {resource.get('issued', '?')}"


def main():
    parser = argparse.ArgumentParser(description="Delete the MTB app's stored oncogenicity predictions.")
    parser.add_argument("--dry-run", action="store_true", help="list what would be deleted, and delete nothing")
    parser.add_argument("--mrn", help="only this patient's predictions")
    args = parser.parse_args()

    try:
        predictions = [resource for resource in find_stored_predictions() if is_stored_prediction(resource)]
    except (urllib.error.URLError, ValueError) as error:
        sys.exit(f"Searching {FHIR_BASE_URL} failed: {error}")

    if args.mrn:
        prefix = f"mtb-{args.mrn.lower()}-onco-"
        predictions = [resource for resource in predictions if resource["id"].startswith(prefix)]

    scope = f"for MRN {args.mrn}" if args.mrn else "for all patients"
    print(f"Found {len(predictions)} stored oncogenicity prediction(s) {scope}.")
    if not predictions:
        return
    if args.dry_run:
        for resource in sorted(predictions, key=lambda item: item["id"]):
            print(f"  {describe(resource)}")
        return

    if input(f"Delete {len(predictions)} prediction(s)? [y/N] ").strip().lower() != "y":
        print("Nothing deleted.")
        return

    deleted = failed = 0
    for resource in predictions:
        try:
            request_json(f"{FHIR_BASE_URL}/Observation/{resource['id']}", method="DELETE")
            deleted += 1
        except (urllib.error.URLError, ValueError) as error:
            failed += 1
            print(f"  Failed to delete {resource['id']}: {error}")
    print(f"Deleted {deleted}, failed {failed}.")


if __name__ == "__main__":
    main()
