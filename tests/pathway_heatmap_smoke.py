"""Real-browser smoke test of the offline sample and cohort heatmap."""
from pathlib import Path
import csv
import os
import sys
import tempfile
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from playwright.sync_api import sync_playwright
from tests.pathway_test_fixture import fixture
from bin._internal.metahopper_pathway_view import read_results
from bin._internal.metahopper_pathway_reports import sample_report,cohort_report,collect_profiles,with_core_display,write_html

with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp);samples=[]
    for name in ('Sample01','Sample02'):
        sample=root/name;native=fixture(sample)
        sample_report(read_results(native,sample),native,sample,sample);samples.append(sample)
    report=cohort_report(samples,root/'master')
    # Add an explicitly synthetic vitamin section to check section navigation.
    data=with_core_display(collect_profiles(samples))
    data['pathways'].append(dict(id='b2',label='Synthetic riboflavin',vitamin='B2'))
    core=next(d for d in data['core_gene_definitions'] if d['pathway']=='p1')
    data['core_gene_definitions'].append(dict(core,pathway='b2',pathways=['b2']))
    data['core_gene_presence'].extend(dict(r,pathway='b2') for r in list(data['core_gene_presence']) if r['pathway']=='p1' and r['component']==core['component'])
    data['summary'].extend(dict(r,pathway='b2') for r in list(data['summary']) if r['pathway']=='p1')
    write_html(data,report,cohort=True)
    with sync_playwright() as p:
        options={'headless':True,'args':['--no-sandbox','--disable-dev-shm-usage']}
        if os.environ.get('METAHOPPER_TEST_BROWSER'):options['executable_path']=os.environ['METAHOPPER_TEST_BROWSER']
        browser=p.chromium.launch(**options);page=browser.new_page(viewport={'width':1400,'height':1000})
        errors=[];page.on('pageerror',lambda e:errors.append(str(e)))
        page.goto(report.as_uri())
        assert page.locator('#pathway').input_value()=='__all_pathways__'
        assert page.locator('#section-title').inner_text()=='All pathways'
        assert page.locator('#pathway optgroup').evaluate_all('(groups)=>groups.map(g=>g.label)')==['Amino acids','B vitamins']
        assert '' not in page.locator('#pathway option').evaluate_all('(options)=>options.map(o=>o.value)')
        assert page.locator('#shown').inner_text().startswith('4 bins × 3 genes')
        page.select_option('#pathway','b2')
        assert page.locator('#section-title').inner_text()=='Synthetic riboflavin'
        assert page.locator('#shown').inner_text().startswith('4 bins × 1 genes')
        with page.expect_download() as download:page.click('#download-tsv')
        selected=root/'vitamin.tsv';download.value.save_as(selected)
        with selected.open() as handle:
            rows=list(csv.DictReader(handle,delimiter='\t'))
            assert len(rows)==4 and {r['pathway'] for r in rows}=={'b2'}
        page.select_option('#pathway','__all_pathways__')
        assert page.locator('#section-title').inner_text()=='All pathways'
        assert page.locator('#shown').inner_text().startswith('4 bins × 3 genes')
        with page.expect_download() as download:page.click('#download-tsv')
        all_table=root/'all.tsv';download.value.save_as(all_table)
        with all_table.open() as handle:
            rows=list(csv.DictReader(handle,delimiter='\t'))
            assert len(rows)==12 and {r['pathway'] for r in rows}=={'p1','b2'}
        with page.expect_download() as download:page.click('#download-svg')
        all_svg=root/'all.svg';download.value.save_as(all_svg)
        assert 'All pathways' in all_svg.read_text()
        import xml.etree.ElementTree as ET
        svg=ET.parse(all_svg).getroot()
        first_row=[float(r.attrib['x']) for r in svg.findall('{http://www.w3.org/2000/svg}rect') if r.attrib.get('y')=='173']
        assert first_row==[301.5,322.5,355.5],first_row
        # The gap after the two p1 genes must not open gene evidence.
        page.locator('#heatmap').click(position={'x':348,'y':180})
        assert page.locator('#close-detail').is_hidden()
        page.locator('#heatmap').click(position={'x':360,'y':180})
        assert page.locator('#close-detail').is_visible()
        assert core['label'] in page.locator('#detail').inner_text()
        page.select_option('#view','pathways')
        assert page.locator('#shown').inner_text().startswith('4 bins × 2 pathways')
        page.select_option('#view','genes')
        page.select_option('#pathway','p1')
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
        with path.open() as handle:
            assert {r['state'] for r in csv.DictReader(handle,delimiter='\t')}=={'present'}
        with page.expect_download() as download:page.click('#download-svg')
        path=root/'filtered.svg';download.value.save_as(path)
        assert '<svg' in path.read_text()
        assert 'Black: present; white: absent' in path.read_text()
        page.select_option('#view','pathways')
        assert page.locator('#shown').inner_text().startswith('1 bins × 1 pathways')
        page.click('#reset')
        assert page.locator('#pathway').input_value()=='__all_pathways__'
        assert page.locator('#section-title').inner_text()=='All pathways'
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
print('Offline pathway sections: All pathways default/reset, group gaps, cell selection, grouped vitamin navigation, core evidence, TSV/SVG and resize passed.')
