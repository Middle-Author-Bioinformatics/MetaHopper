"""Open the standalone curation report in Chromium, without network access."""
import os
from pathlib import Path
import sys
import tempfile

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from bin._internal.metahopper_v2_report import render_report
from playwright.sync_api import sync_playwright


with tempfile.TemporaryDirectory() as folder:
    report=Path(folder)/'Sample01.html'
    data=dict(catalogue_sha256='fixture',candidate_signature='fixture',phase='expanded',
              scg=dict(total_markers=4),points=[
        dict(id='a',length=10000,GC=40,coverage=12,coding_density=.8,circular=True,scg={'A':1},**{'4PC1':-1,'4PC2':1}),
        dict(id='b',length=20000,GC=60,coverage=24,coding_density=.9,circular=False,scg={'A':1,'B':1},**{'4PC1':1,'4PC2':-1})],
        bins=[dict(id='first',label='First',set='taxonomy_genus',members=['a'],quality={}),
              dict(id='second',label='Second',set='taxonomy_genus',members=['b'],quality={})],
        reports=dict(phyloflash_failure=dict(error='EMIRGE failed',log='/data/Sample01/logs/phyloflash.log',log_relative='logs/phyloflash.log')))
    report.write_text(render_report(data,'Sample01'))
    with sync_playwright() as p:
        options=dict(headless=True,args=['--no-sandbox','--disable-dev-shm-usage'])
        if os.environ.get('METAHOPPER_TEST_BROWSER'):options['executable_path']=os.environ['METAHOPPER_TEST_BROWSER']
        browser=p.chromium.launch(**options);page=browser.new_page(viewport=dict(width=1500,height=1000))
        errors=[];page.on('pageerror',lambda error:errors.append(str(error)))
        page.goto(report.as_uri())
        assert page.locator('#sort_mean_coverage').inner_text()=='Mean coverage (×)'
        first=page.locator('#rows tr').filter(has=page.get_by_role('button',name='First',exact=True))
        assert '1 / 1' in first.inner_text()
        assert first.locator('td').nth(5).inner_text()=='12'
        page.get_by_role('button',name='First',exact=True).click();page.fill('#label','Merged');page.click('#assign')
        assert '25.0% complete · 0.0% redundant' in page.locator('#savedBins').inner_text()
        page.click('#binsTab');page.get_by_role('button',name='Second',exact=True).click()
        page.fill('#label','Merged');page.click('#assign')
        assert '50.0% complete · 25.0% redundant' in page.locator('#savedBins').inner_text()
        page.click('#undo')
        assert '25.0% complete · 0.0% redundant' in page.locator('#savedBins').inner_text()
        assert page.locator('#x').input_value()=='4PC1'
        page.click('#phyloflashTab')
        assert 'EMIRGE failed' in page.locator('#phyloflashPanel').inner_text()
        assert '/data/Sample01/logs/phyloflash.log' in page.locator('#phyloflashPanel').inner_text()
        assert not errors,errors
        browser.close()
print('Offline curation browser check passed: circularity, coverage, saved SCGs, undo, PCA and failed survey.')
