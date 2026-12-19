"""Run from the ProtVis source root with the study files in ../inputs."""
from playwright.sync_api import sync_playwright, expect
import os, shutil, zipfile, pathlib, sys
with sync_playwright() as pw:
    browser=pw.chromium.launch(executable_path=os.getenv('CHROME_BIN'),headless=True,args=['--no-sandbox'])
    page=browser.new_page(viewport={'width':1280,'height':850},accept_downloads=True)
    page.on('pageerror',lambda e: print(e,flush=True))
    page.on('response',lambda r: print(r.url,r.status,flush=True) if r.status>=400 else None)
    page.goto('http://127.0.0.1:'+os.environ.get('PROTVIS_PORT','3857'))
    status=page.locator('#publication-status')
    expect(status).to_have_text('Ready',timeout=20000)
    page.get_by_label('Upload files').check()
    page.locator('#publication-run').click()
    expect(status).to_contain_text('Provide all three',timeout=10000)
    page.get_by_label('Study files').check()
    expect(page.locator('#publication-nulls')).to_be_checked()
    page.locator('#publication-run').click()
    page.wait_for_function("() => /Completed|Run failed/.test(document.querySelector('#publication-status').textContent)",timeout=360000)
    print(status.inner_text(),flush=True)
    expect(status).to_contain_text('Completed.')
    expect(page.locator('#publication-counts tbody tr')).to_have_count(5)
    expect(page.locator('#publication-scores tbody tr')).to_have_count(6)
    for label in ['Differential abundance','PCA','Enrichment curves']:
        page.get_by_label(label,exact=True).check()
        page.wait_for_timeout(900)
        expect(page.locator('#publication-plot img')).to_be_visible()
        assert not page.locator('.shiny-output-error').count()
    with page.expect_download(timeout=180000) as dl:
        page.locator('#publication-download').click()
    path=sys.argv[1] if len(sys.argv)>1 else 'results.zip'
    dl.value.save_as(path)
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        assert {'S6.csv','S9.csv','analysis.rds','Summary.pdf','GSEA_hits.csv'}<=set(z.namelist())
    page.get_by_label('Upload files').check()
    expect(page.locator('#publication-download')).to_have_count(0)
    print('Browser test passed',flush=True)
    browser.close()
