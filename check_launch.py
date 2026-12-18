"""Check local launch requirements and the deployed HTTPS endpoint.

Run: python check_launch.py --domain your-domain.com
"""
import argparse
import glob
import os
import re
import sys
import urllib.error
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
STATIC = os.path.join(HERE, "static")
results = []


def check(name, ok, detail=""):
    results.append(ok)
    print(("PASS  " if ok else "FAIL  ") + name + (f"  ({detail})" if detail else ""))


def read_text(path):
    with open(path, encoding="utf-8") as source:
        return source.read()


def local_checks():
    pages = glob.glob(os.path.join(STATIC, "*.html"))
    text = {os.path.basename(path): read_text(path) for path in pages}
    placeholders = sorted({
        f"{name}: {match}"
        for name, contents in text.items()
        for match in re.findall(r"\[[A-Z][A-Z ]{3,}\]", contents)
    })
    check("Privacy and terms placeholders filled in", not placeholders, ", ".join(placeholders[:6]))
    check("Privacy page exists", "privacy.html" in text)
    check("Terms page exists", "terms.html" in text)

    index = text.get("index.html", "")
    bundle_path = os.path.join(STATIC, "app.js")
    bundle = read_text(bundle_path) if os.path.isfile(bundle_path) else ""
    check("Privacy and terms linked", "/privacy" in bundle and "/terms" in bundle)
    check("Page description exists", bool(re.search(r'<meta\s+name="description"', index, re.I)))
    check("External app.js and app.css are linked", "/app.js" in index and "/app.css" in index)
    source_path = os.path.join(HERE, "frontend", "src", "App.jsx")
    source = read_text(source_path) if os.path.isfile(source_path) else ""
    inline_code = any(
        re.search(r"<style\b|\sstyle\s*=", contents, re.I)
        or any(not re.search(r"\bsrc\s*=", attrs, re.I)
               for attrs in re.findall(r"<script\b([^>]*)>", contents, re.I))
        for contents in text.values()
    )
    check("No inline scripts or styles", not inline_code and not re.search(r"\bstyle\s*=", source))

    favicon_files = ("favicon.svg", "favicon.ico", "apple-touch-icon.png")
    icons_exist = all(os.path.isfile(os.path.join(STATIC, name)) for name in favicon_files)
    icons_linked = all("/favicon.svg" in contents for contents in text.values()) and all(
        f"/{name}" in index for name in favicon_files
    )
    check("Favicon, ICO and Apple touch icon exist and are linked", icons_exist and icons_linked)

    robots_path = os.path.join(STATIC, "robots.txt")
    robots = read_text(robots_path) if os.path.isfile(robots_path) else ""
    check("robots.txt disallows API indexing", "Disallow: /api/" in robots)

    tags = [
        name for name, contents in text.items()
        if re.search(r"(made|built|generated|powered) (with|by) (ai|claude|chatgpt|gpt|lovable|bolt|v0)", contents, re.I)
    ]
    check("No 'made with AI' tag", not tags, ", ".join(tags))


class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, request, response, code, message, headers, new_url):
        return None


def fetch_status(url, opener=None):
    try:
        response = (opener or urllib.request).urlopen(url, timeout=15)
        return response.status, response.headers, response.geturl()
    except urllib.error.HTTPError as error:
        return error.code, error.headers, url


def fetch_body(url):
    try:
        with urllib.request.urlopen(url, timeout=15) as response:
            return response.status, response.read()
    except urllib.error.HTTPError as error:
        return error.code, b""


def domain_checks(domain):
    domain = domain.strip().removeprefix("https://").removeprefix("http://").rstrip("/")
    base = f"https://{domain}"
    status, headers, final_url = fetch_status(f"{base}/")
    check("HTTPS homepage and valid certificate", status == 200 and final_url.startswith("https://"), domain)
    health_status, health_body = fetch_body(f"{base}/api/health")
    check("API health endpoint", health_status == 200 and b'"ok"' in health_body)

    csp = headers.get("Content-Security-Policy", "")
    directives = {
        part.strip().split()[0]: part.strip().split()[1:]
        for part in csp.split(";") if part.strip()
    }
    script_policy = directives.get("script-src", [])
    style_policy = directives.get("style-src", [])
    check(
        "Strict content security policy",
        bool(script_policy)
        and "'self'" in script_policy
        and bool(style_policy)
        and "'self'" in style_policy
        and "'unsafe-inline'" not in csp
        and "'unsafe-eval'" not in csp
        and directives.get("object-src") == ["'none'"]
        and directives.get("base-uri") == ["'self'"]
        and directives.get("frame-ancestors") == ["'none'"],
    )
    check("nosniff header", headers.get("X-Content-Type-Options", "").lower() == "nosniff")
    check("No framing header", headers.get("X-Frame-Options", "").lower() == "deny")
    check("No-referrer header", headers.get("Referrer-Policy", "").lower() == "no-referrer")

    for path in ("/privacy", "/terms"):
        status, _, _ = fetch_status(base + path)
        check(f"{path} short link", status == 200)

    for path in ("/docs", "/redoc", "/openapi.json"):
        status, _, _ = fetch_status(base + path)
        check(f"{path} hidden", status in (404, 410))

    status, js_headers, _ = fetch_status(base + "/app.js")
    check("JavaScript served with explicit MIME type", status == 200 and "javascript" in js_headers.get("Content-Type", "").lower())
    status, css_headers, _ = fetch_status(base + "/app.css")
    check("CSS served with explicit MIME type", status == 200 and "text/css" in css_headers.get("Content-Type", "").lower())

    opener = urllib.request.build_opener(NoRedirect)
    status, redirect_headers, _ = fetch_status(f"http://{domain}/", opener)
    location = redirect_headers.get("Location", "")
    check(
        "HTTP redirects to HTTPS",
        status in (301, 302, 307, 308) and location.startswith("https://"),
        f"status={status}, location={location}",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--domain", help="deployed hostname, without the scheme")
    args = parser.parse_args()

    local_checks()
    if args.domain:
        try:
            domain_checks(args.domain)
        except (OSError, urllib.error.URLError, ValueError) as error:
            check("Deployed HTTPS checks", False, str(error)[:160])
    else:
        check("Deployed HTTPS checks", False, "run again with --domain your-domain.com")

    print("\nREADY TO LAUNCH" if all(results) else "\nNOT READY: fix the FAIL lines above")
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
