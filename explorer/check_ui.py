"""Offline Firefox smoke test for the bundled instrument."""
import json
import os
from pathlib import Path
import xml.etree.ElementTree as ET

from playwright.sync_api import sync_playwright


def exercise(page):
    errors = []
    page.on("pageerror", lambda exc: errors.append(str(exc)))
    page.on("request", lambda r: errors.append(r.url) if r.url.startswith("http") else None)
    page.set_default_timeout(12000)
    page.goto(Path(__file__).with_name("index.html").resolve().as_uri()+"#entanglement")
    get = page.locator
    assert get("#modelZ").inner_text() == "+0.497"
    assert get("#refZ").inner_text() == "+0.566"
    assert get("#entStrip").is_visible()
    assert get(".metric b").all_inner_texts() == ["0.0381", "0.0119", "0.0031"]
    assert "0.341" in get("#summary").inner_text()
    assert "0.130–0.523" in get("#summary").inner_text()
    get('[data-n="3"]').click()
    assert "0.00032" in get("#foot").inner_text()
    get('[data-n="2"]').click()
    get("#revival").click()
    assert len(get(".metric em").all()) == 3
    assert get(".metric em").first.inner_text() == "0.0455"
    assert "0.319" in get("#foot").inner_text()
    get("#correlate").click()
    assert not get("#entStrip").is_visible()
    assert get(".metric b").all_inner_texts()[:2] == ["0.1771", "0.2411"]
    get("#current").click()
    assert "−0.201" in get("#summary").inner_text()
    get("#revival").click()
    assert "+0.246" in get("#summary").inner_text()
    get("#pin").click()
    get("#plot").focus()
    page.keyboard.press("Home")
    assert get("#modelZ").inner_text() == "+1.000"
    get("#correlate").click()
    assert "—" in get("#summary").inner_text()
    get("#plot").focus()
    page.keyboard.press("End")
    assert get("#seek").input_value() == "260"
    get("#entangle").click()
    get("#entPlot").click()
    assert 121 <= int(get("#seek").input_value()) <= 131
    get("#correlate").click()
    box = get("#plot").bounding_box()
    page.mouse.move(box["x"]+50, box["y"]+40)
    page.mouse.down()
    page.mouse.move(box["x"]+box["width"]*.55, box["y"]+40, steps=6)
    page.mouse.up()
    assert 126 < int(get("#seek").input_value()) < 158
    get("#overlay").uncheck()
    assert not get("#refZ").inner_text()
    get("#overlay").check()
    get("#play").click()
    page.wait_for_timeout(400)
    get("#play").click()
    assert int(get("#seek").input_value()) > 141
    for width in [1280, 820, 390, 320]:
        page.set_viewport_size({"width": width, "height": 830})
        for n in [3, 1, 2]:
            get(f'[data-n="{n}"]').click()
            get("#correlate").click()
            assert get(".metric").count() == n*(n+1)//2
            get("#current").click()
            assert get(".metric").count() == 2**n
            get("#pin").click()
            assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
            get("#entangle").click()
            assert get(".metric em").count() == n*(n+1)//2
            assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
            assert get("#entCursor circle").count() == 4
            get("#pin").click()
    page.set_viewport_size({"width": 390, "height": 844})
    for n in [1, 2, 3]:
        get(f'[data-n="{n}"]').click()
        get("#edit").click()
        get("#fast").click()
        get("#det").fill("0.3")
        get("#spin").select_option("-1")
        get("#eta0").fill("0")
        if n == 2:
            get("#nbar0").fill("0")
            get("#nbar1").fill("0")
        get("#steps").fill("31")
        get("#cycles").fill("16")
        get("#form .solid").click()
        page.wait_for_function("document.getElementById('status').textContent.includes('31 / 31')")
        get("#plot").focus()
        page.keyboard.press("Home")
        assert get("#modelZ").inner_text() == "−1.000"
        page.keyboard.press("End")
        assert get("#refZ").inner_text() == "—"
        get("#correlate").click()
        assert get(".metric b").first.inner_text() == "0.0000"
        get("#entangle").click()
        assert get(".metric b").first.inner_text() == "0.0000"
        if n == 2:
            assert "pure state" in get("#summary").inner_text()
        assert not get("#alert").is_visible()
    get("#save").click()
    for extension in ("json", "csv", "svg"):
        with page.expect_download() as downloaded:
            get("#"+extension).click()
        data = downloaded.value.path().read_text(encoding="utf-8")
        if extension == "json":
            record = json.loads(data)
            assert len(record["frames"]) == 31 and record["config"]["spin"] == -1
            assert all(len(f["ln"]) == 6 and f["ef"][0] <= f["ef"][1] for f in record["frames"])
        elif extension == "csv":
            assert len(data.splitlines()) == 32 and data.rstrip().endswith(",")
            assert "logneg_spin_all,ef_low_ebit,ef_high_ebit" in data.splitlines()[0]
            assert all(len(line.split(",")) == 14 for line in data.splitlines())
        else:
            assert ET.fromstring(data).tag.endswith("svg")
            assert "Log negativity" in data
    page.keyboard.press("Escape")
    get("#reset").click()
    assert get("#modelZ").inner_text() == "+1.000"
    assert not errors, errors


if __name__ == "__main__":
    with sync_playwright() as pw:
        browser = pw.firefox.launch(executable_path=os.environ.get("FIREFOX_BIN"))
        try:
            exercise(browser.new_page(viewport={"width": 1280, "height": 850}))
            print("Offline trace, playback, paired samples, layouts, custom models and exports passed.")
        finally:
            browser.close()
