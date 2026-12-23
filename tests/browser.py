"""Run against the live container from the repo root. Uses only the demo."""

import os
from pathlib import Path

from playwright.sync_api import sync_playwright

url = os.getenv("VG_URL", "http://127.0.0.1:8731")
out = Path("output/playwright")
out.mkdir(parents=True, exist_ok=True)
with sync_playwright() as p:
    browser = p.chromium.launch(channel=os.getenv("BROWSER", "chrome"), headless=True)
    page = browser.new_page(viewport={"width": 1440, "height": 900})
    page.set_default_timeout(12000)
    errors = []
    remote = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.on(
        "console",
        lambda m: (
            print(m.type, m.text[:220]) if m.type in ("error", "warning") else None
        ),
    )
    page.on(
        "request",
        lambda r: (
            remote.append(r.url)
            if r.url.startswith("http") and not r.url.startswith(url + "/")
            else None
        ),
    )
    page.on(
        "response", lambda r: print(r.status, r.url) if "/tracks/" in r.url else None
    )
    page.goto(url)
    page.wait_for_selector("tbody tr")
    page.screenshot(path=out / "workspace.png")
    page.locator("button.gene").first.click()
    page.wait_for_function("""() => browser?.trackViews.some(v => v.viewports.some(
        p => p.cachedFeatures?.coverageMap?.maximum > 0 && p.cachedFeatures?.packedGroups?.size > 0))""")
    print("IGV coverage and packed read groups loaded")
    page.wait_for_timeout(400)
    page.screenshot(path=out / "reads.png")
    print(page.locator("#body").inner_text()[:600])
    print("errors", errors, "remote", remote)
    page.locator("#close").click()
    page.get_by_text("Genes with a heterozygous SNV and a deletion", exact=True).click()
    page.wait_for_selector("tbody tr")
    print("paired genes", page.locator(".gene").all_inner_texts())
    assert page.locator(".gene").all_inner_texts() == ["BRAF", "FANCA", "MSH2", "NF1"]
    page.screenshot(path=out / "paired.png")

    def ask(q):
        page.locator("#ask").fill(q)
        page.locator("#ask").press("Enter")
        page.wait_for_selector("#compose button:enabled")

    page.locator("#clear").click()
    page.wait_for_selector("tbody tr")
    ask("Show compound het SNV or SV pairs")
    assert page.locator("#total").inner_text() == "171"
    assert "171 unresolved" in page.locator("#filters").inner_text()
    ask("Only mixed pairs")
    page.wait_for_selector(".member")
    print("Mixed candidate pairs", page.locator("#total").inner_text())
    page.screenshot(path=out / "pairs.png")
    page.locator("tbody .link").first.click()
    assert "No shared" in page.locator("#body").inner_text()
    page.locator("#close").click()
    page.locator("tbody tr:first-child [data-side=second]").click()
    page.wait_for_function("""() => browser?.trackViews.some(v => v.viewports.some(
        p => p.cachedFeatures?.coverageMap?.maximum > 0 && p.cachedFeatures?.packedGroups?.size > 0))""")
    page.locator("#close").click()
    print("Candidate pairs and second-locus IGV passed")
    ask("Show variants in BRCA1")
    assert set(page.locator(".gene").all_inner_texts()) == {"BRCA1"}
    ask("Only heterozygous")
    assert page.locator(".gene").count() > 0
    assert set(page.locator("tbody td:nth-child(5)").all_inner_texts()) <= {
        "0/1",
        "1/0",
        "0|1",
        "1|0",
    }
    ask("Only with supporting RNA evidence")
    assert (
        page.locator("tbody tr").count() == 0
        and "RNA" in page.locator(".error").last.inner_text()
    )
    page.locator("#clear").click()
    page.wait_for_selector("tbody tr")
    assert (
        page.locator("tbody a").first.get_attribute("href")
        == "https://www.ncbi.nlm.nih.gov/clinvar/variation/36573/"
    )
    page.get_by_text("Show all structural variants", exact=True).click()
    page.wait_for_selector("tbody tr")
    assert page.locator("#total").inner_text() == "13"
    page.locator("#genes").click()
    page.wait_for_selector("tbody tr")
    page.locator("#variants").click()
    page.wait_for_selector("tbody tr")
    page.locator("#clear").click()
    page.wait_for_selector("tbody tr")
    page.locator('[data-demo="clinvar-v3"]').click()
    page.wait_for_selector("tbody tr")
    page.get_by_text(
        "Show pathogenic or likely pathogenic variants", exact=True
    ).click()
    page.wait_for_selector("tbody tr")
    assert page.locator("#total").inner_text() == "36"
    page.screenshot(path=out / "clinvar.png")
    ask("And then any that have a deletion")
    assert page.locator("#total").inner_text() == "18"
    page.screenshot(path=out / "deletions.png")
    page.locator("tbody .significance").first.click()
    assert "Review status" in page.locator("#body").inner_text()
    assert "Transcript annotations" in page.locator("#body").inner_text()
    page.screenshot(path=out / "annotations.png")
    page.locator("#close").click()
    page.locator('[aria-label="Narrow by Impact"]').select_option(label="HIGH")
    page.wait_for_selector("tbody tr")
    print("P/LP deletions with HIGH impact", page.locator("#total").inner_text())
    assert set(page.locator("tbody .levels .tag").all_inner_texts()) == {"HIGH"}
    page.locator("#dataset").select_option("repeats-v3")
    page.wait_for_selector("tbody tr")
    ask("Show STRs with more than 10 repeats")
    assert page.locator("#total").inner_text() == "16"
    page.screenshot(path=out / "str.png")
    ask("Show CAG repeats")
    assert page.locator("#total").inner_text() == "1"
    assert "11.7 copies" in page.locator("tbody").inner_text()
    print("ClinVar, ANN and STR browser checks passed")
    page.locator("#dataset").select_option("hg002-v3")
    page.wait_for_selector("tbody tr")
    if os.getenv("VG_IMPORT"):
        page.locator("#import").click()
        page.locator("[name=name]").fill("Browser import")
        page.locator("[name=assembly]").select_option("GRCh37")
        page.locator("[name=vcf]").set_input_files("demo/HG002.GRCh37.vcf")
        page.locator("[name=bam]").set_input_files("demo/HG002.bam")
        page.locator("#files button.primary").click()
        page.wait_for_selector("#files", state="detached")
        page.wait_for_selector("tbody tr")
        assert "Browser import" in page.locator("#dataset option:checked").inner_text()
        assert "BAM indexed" in page.locator("#bam").inner_text()
        ask("Show variants where a stretch of DNA is missing")
        assert page.locator("#total").inner_text() == "4"
        page.locator("#dataset").select_option("hg002-v3")
        page.wait_for_selector("tbody tr")
        assert page.locator("#total").inner_text() == "268"
        assert not page.locator(".bubble").count()
        print("UI import, automatic BAI, model paraphrase and dataset switch passed")
    page.set_viewport_size({"width": 390, "height": 844})
    page.screenshot(path=out / "phone.png", full_page=True)
    assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
    assert not errors and not remote, (errors, remote)
    browser.close()
