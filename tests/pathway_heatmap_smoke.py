"""Real-browser smoke test of the offline sample and cohort heatmap."""
from pathlib import Path
import os
import sys
import tempfile
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from playwright.sync_api import sync_playwright
from tests.pathway_test_fixture import fixture
from bin._internal.metahopper_pathway_view import read_results
from bin._internal.metahopper_pathway_reports import sample_report,cohort_report

with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp);samples=[]
    for name in ('Sample01','Sample02'):
        sample=root/name;native=fixture(sample)
        sample_report(read_results(native,sample),native,sample,sample);samples.append(sample)
    report=cohort_report(samples,root/'master')
    with sync_playwright() as p:
        options={'headless':True,'args':['--no-sandbox','--disable-dev-shm-usage']}
        if os.environ.get('METAHOPPER_TEST_BROWSER'):options['executable_path']=os.environ['METAHOPPER_TEST_BROWSER']
        browser=p.chromium.launch(**options);page=browser.new_page(viewport={'width':1400,'height':1000})
        errors=[];page.on('pageerror',lambda e:errors.append(str(e)))
        page.goto(report.as_uri())
        assert page.locator('#shown').inner_text().startswith('4 bins × 2 gene components')
        assert page.locator('#legend .key').all_text_contents()==['Present','Absent']
        assert 'omitted' in page.locator('#shown').inner_text().lower()
        page.select_option('#sample','Sample01');page.select_option('#symbiont','A')
        assert page.locator('#shown').inner_text().startswith('1 bins × 2')
        page.locator('#heatmap').click(position={'x':310,'y':180})
        assert 'c0000001_1' in page.locator('#detail').inner_text()
        assert 'Present' in page.locator('#detail').inner_text()
        with page.expect_download() as download:page.click('#download-tsv')
        path=root/'filtered.tsv';download.value.save_as(path)
        assert len(path.read_text().splitlines())==3
        import csv
        with path.open() as handle:
            assert {r['state'] for r in csv.DictReader(handle,delimiter='\t')}=={'present'}
        with page.expect_download() as download:page.click('#download-svg')
        path=root/'filtered.svg';download.value.save_as(path)
        assert '<svg' in path.read_text()
        assert 'Black: present; white: absent' in path.read_text()
        page.select_option('#view','pathways')
        assert page.locator('#shown').inner_text().startswith('1 bins × 1 pathways')
        page.click('#reset')
        assert 'Select a gene or pathway cell' in page.locator('#detail').inner_text()
        page.select_option('#symbiont','Failed')
        assert page.locator('#empty').is_visible()
        page.click('#reset')
        page.fill('#query','NO_SUCH_TARGET_928371')
        assert page.locator('#empty').is_visible()
        page.click('#reset');page.set_viewport_size({'width':650,'height':850})
        page.locator('#viewport').evaluate('(e)=>{e.scrollLeft=100;e.dispatchEvent(new Event("scroll"));}')
        page.wait_for_timeout(100)
        assert not errors,errors
        browser.close()
print('Offline pathway heatmap: sample/symbiont filters, evidence, views, TSV/SVG exports, empty state, reset and resize passed.')
