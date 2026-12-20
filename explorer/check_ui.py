"""Exercise the standalone file with Playwright Firefox, or set CHROMIUM_BIN."""
import csv
import io
import json
import os
from pathlib import Path
import xml.etree.ElementTree as ET

from playwright.sync_api import sync_playwright


def download(page, extension):
    with page.expect_download() as downloaded:
        page.locator("#" + extension).click()
    return downloaded.value.path().read_text(encoding="utf-8")


def trace_csv(page):
    rows = list(csv.DictReader(io.StringIO(download(page, "csv"))))
    assert all(None not in row and None not in row.values() for row in rows)
    return rows


def check_network_scope(page, n, cutoff):
    """Keep the live cutoff and simulation label inside the visible graphic."""
    badge = page.locator("#graph svg #networkScope")
    expected = f"Simulation only · N = {n} · cutoff {cutoff}"
    if n == 3 and cutoff < 11:
        expected += " · Qualitative"
    assert badge.is_visible() and badge.text_content() == expected
    assert expected in page.locator("#graph").get_attribute("aria-label")
    assert badge.evaluate("""text => {
        const box = text.getBBox(), view = text.ownerSVGElement.viewBox.baseVal;
        return box.x >= view.x && box.y >= view.y &&
            box.x + box.width <= view.x + view.width &&
            box.y + box.height <= view.y + view.height;
    }""")


def check_cutoff(page):
    """Pin the weak-edge comparison, then move away from the validated samples."""
    get = page.locator
    get('[data-n="3"]').click()
    assert "98.286" in get("#cutoff").inner_text()
    assert get(".metric b").all_inner_texts() == ["<10⁻⁹"] * 6
    assert get("#graph path[stroke-dasharray]").count() == 6
    get("#pin").click()
    for control in ("correlate", "current", "entangle"):
        get("#" + control).click()
        check_network_scope(page, 3, 6)
        warning = get("#cutoffWarning")
        assert warning.is_visible() and "Qualitative" in warning.inner_text()
        assert "convergence" in warning.inner_text() and "11 in Table II" in warning.inner_text()
    assert "0.00032" in get("#foot").inner_text()
    assert "Pinned" in get("#foot").inner_text()
    get("#prev").click()
    assert "0.00024" in get("#foot").inner_text() and "0.00032" in get("#foot").inner_text()
    get("#save").click()
    record = json.loads(download(page, "json"))
    assert record["pinned"] == 60 and record["selected"] == 59
    assert "Qualitative" in record["warning"]
    assert set(record["cutoffChecks"]) == {"59", "60"}
    assert abs(record["cutoffChecks"]["60"]["mode2"] - 0.0003164) < 1e-7
    rows = trace_csv(page)
    assert [i for i, row in enumerate(rows) if row["nc11_ln_spin_m2"]] == [59, 60]
    for i in (59, 60):
        high = record["cutoffChecks"][str(i)]
        assert float(rows[i]["nc11_ln_spin_m2"]) == high["mode2"]
        assert float(rows[i]["nc11_ln_spin_all"]) == high["joint"]
    page.keyboard.press("Escape")
    get("#pin").click()
    get("#next").click()
    get("#next").click()
    assert "0.00032" not in get("#foot").inner_text()
    assert get("#cutoffWarning").is_visible()
    get("#prev").click()
    get("#edit").click()
    get("#nc").fill("11")
    assert get("#nc").evaluate("el => el.validity.rangeOverflow")
    get("#form .solid").click()
    assert get("#settings").is_visible()
    page.keyboard.press("Escape")
    get('[data-n="2"]').click()


def check_on_demand(page):
    """Distinguish an uncached frame from a computed, unresolved edge."""
    get = page.locator
    get('[data-n="2"]').click()
    get("#edit").click()
    get("#nc").fill("12")  # 338 states triggers the on-demand worker.
    get("#steps").fill("5")
    get("#form .solid").click()
    page.wait_for_function("document.getElementById('status').textContent.includes('On demand')")
    get("#save").click()
    record = json.loads(download(page, "json"))
    rows = trace_csv(page)
    assert len(rows) == len(record["frames"]) == 5
    assert [i for i, f in enumerate(record["frames"]) if f is not None] == [record["selected"]]
    for i, row in enumerate(rows):
        assert row["model_sigma_z"] and row["model_minus_figure2a"]
        for key in ("logneg_spin_all", "logneg_spin_m1", "ef_low_ebit", "ef_high_ebit"):
            assert bool(row[key]) == (i == record["selected"])
    get("#calculate").click()
    page.wait_for_function("document.getElementById('status').textContent.includes('5 / 5')")
    get("#save").click()
    assert all(row["logneg_spin_all"] for row in trace_csv(page))
    page.keyboard.press("Escape")


def exercise(page):
    errors = []
    page.on("pageerror", lambda exc: errors.append(str(exc)))
    page.on("request", lambda r: errors.append(r.url) if r.url.startswith("http") else None)
    page.set_default_timeout(12000)
    page.goto(Path(__file__).with_name("index.html").resolve().as_uri()+"#entanglement")
    get = page.locator
    check_network_scope(page, 2, 20)
    assert get("#modelZ").inner_text() == "+0.497"
    assert get("#refZ").inner_text() == "+0.566"
    assert get("#residual").inner_text() == "−0.06842"
    assert get("#entStrip").is_visible()
    assert get(".metric b").all_inner_texts() == ["0.0381", "0.0119", "0.0031"]
    assert "0.341" in get("#summary").inner_text()
    assert "0.130–0.523" in get("#summary").inner_text()
    check_cutoff(page)
    get("#revival").click()
    assert len(get(".metric em").all()) == 3
    assert get(".metric em").first.inner_text() == "0.0455"
    assert "0.319" in get("#foot").inner_text()
    get("#correlate").click()
    assert not get("#entStrip").is_visible()
    assert "3.664" in get("#deff").inner_text()
    assert "1.95" in get("#summary").inner_text()
    assert get(".metric b").all_inner_texts()[:2] == ["0.1771", "0.2411"]
    get("#current").click()
    assert "Transition channels" in get("#tableTitle").text_content()
    assert "−0.201" in get("#summary").inner_text()
    get("#revival").click()
    assert "+0.246" in get("#summary").inner_text()
    assert get("#residual").inner_text() == "−0.00094"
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
    get("#plot").scroll_into_view_if_needed()
    box = get("#plot").bounding_box()
    page.mouse.move(box["x"]+50, box["y"]+40)
    page.mouse.down()
    page.mouse.move(box["x"]+box["width"]*.55, box["y"]+40, steps=6)
    page.mouse.up()
    assert 126 < int(get("#seek").input_value()) < 158
    get("#overlay").uncheck()
    assert not get("#refZ").inner_text()
    assert not get("#residual").inner_text()
    get("#overlay").check()
    before = int(get("#seek").input_value())
    get("#play").click()
    page.wait_for_function("i => Number(document.getElementById('seek').value) > i", arg=before)
    get("#play").click()
    for width in [1280, 820, 390, 320]:
        page.set_viewport_size({"width": width, "height": 830})
        for n in [3, 1, 2]:
            get(f'[data-n="{n}"]').click()
            get("#correlate").click()
            check_network_scope(page, n, 6 if n == 3 else 20)
            assert get(".metric").count() == n*(n+1)//2
            assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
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
        check_network_scope(page, n, {1: 15, 2: 7, 3: 3}[n])
        get("#plot").focus()
        page.keyboard.press("Home")
        assert get("#modelZ").inner_text() == "−1.000"
        page.keyboard.press("End")
        assert get("#refZ").inner_text() == "—"
        assert get("#residual").inner_text() == "—"
        get("#correlate").click()
        assert get(".metric b").first.inner_text() == "<10⁻¹⁰"
        get("#entangle").click()
        assert get(".metric b").first.inner_text() == "<10⁻⁹"
        if n == 2:
            assert "pure state" in get("#summary").inner_text()
        assert not get("#alert").is_visible()
    get("#save").click()
    record = json.loads(download(page, "json"))
    assert len(record["frames"]) == 31 and record["config"]["spin"] == -1
    assert all(len(f["ln"]) == 6 and f["ef"][0] <= f["ef"][1] for f in record["frames"])
    assert "Fock" in record["conventions"]["frame"]
    assert record["residual"][-1] is None
    assert not record["cutoffChecks"]  # Custom settings lack preset convergence checks.
    rows = trace_csv(page)
    assert len(rows) == 31
    for i, row in enumerate(rows):
        frame = record["frames"][i]
        assert float(row["logneg_spin_all"]) == frame["lnAll"]
        assert [float(row[k]) for k in ("ef_low_ebit", "ef_high_ebit")] == frame["ef"]
        assert "Fock" in row["frame"] and "Qualitative" in row["warning"]
        assert int(row["spin"]) == -1 and float(row["detuning_MHz"]) == 0.3
        assert int(row["cutoff"]) == 3 and float(row["retained"]) == record["retained"]
        for name in ("thermal", "geometry", "displacement"):
            assert row[name] == record["conventions"][name]
        assert [float(val) for val in row["eta"].split()] == record["config"]["eta"]
        assert not row["nc11_ln_spin_m2"] and not row["nc11_ln_spin_all"]
        if float(row["t_over_tau"]) <= 13:
            delta = float(row["model_sigma_z"]) - float(row["figure2a_digitized_ed"])
            assert float(row["model_minus_figure2a"]) == record["residual"][i] == delta
        else:
            assert row["model_minus_figure2a"] == row["figure2a_digitized_ed"] == ""
    svg = ET.fromstring(download(page, "svg"))
    assert svg.tag.endswith("svg") and "Log negativity" in "".join(svg.itertext())
    badge = svg.find("{*}text[@id='networkScope']")
    assert badge.text == get("#networkScope").text_content()
    assert float(badge.attrib["y"]) > float(svg.attrib["viewBox"].split()[1])
    metadata = json.loads(svg.find("{*}metadata").text)
    assert metadata["config"] == record["config"]
    assert metadata["warning"] == record["warning"]
    page.keyboard.press("Escape")
    get("#reset").click()
    assert get("#modelZ").inner_text() == "+1.000"
    check_on_demand(page)
    assert not errors, errors


if __name__ == "__main__":
    with sync_playwright() as pw:
        if chromium := os.environ.get("CHROMIUM_BIN"):
            browser = pw.chromium.launch(executable_path=chromium)
        else:
            browser = pw.firefox.launch(executable_path=os.environ.get("FIREFOX_BIN"))
        try:
            exercise(browser.new_page(viewport={"width": 1280, "height": 850}))
            print("Offline trace, playback, paired samples, layouts, custom models and exports passed.")
        finally:
            browser.close()
