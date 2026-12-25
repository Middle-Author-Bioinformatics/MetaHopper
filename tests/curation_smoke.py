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
        page.click('#plotTab');page.uncheck('#hideSaved')
        swatches=page.locator('#legend input[type="color"]')
        assert swatches.count()==2
        assert swatches.nth(0).input_value()!=swatches.nth(1).input_value()
        swatch=page.get_by_label('Colour for Second',exact=True)
        swatch.evaluate("node => {node.value='#123456';node.dispatchEvent(new Event('input',{bubbles:true}));}")
        page.fill('#q','Second');assert page.get_by_label('Colour for Second',exact=True).input_value()=='#123456'
        page.fill('#q','');assert page.get_by_label('Colour for Second',exact=True).input_value()=='#123456'
        page.click('#resetColors');assert page.get_by_label('Colour for Second',exact=True).input_value()!='#123456'

        # A one-base connector must remain selectable without widening its length bar.
        graph_report=Path(folder)/'Graph.html'
        graph_points=data['points']+[dict(id='island',length=5000,GC=45,coverage=0,coding_density=.7)]
        gfa='\n'.join(['H\tVN:Z:1.0','S\ta\t*\tLN:i:10000','S\ttiny\t*\tLN:i:1',
                       'S\tb\t*\tLN:i:20000','S\tisland\t*\tLN:i:5000',
                       'L\ta\t+\ttiny\t-\t0M','L\ttiny\t-\tb\t+\t0M'])+'\n'
        graph_data=dict(catalogue_sha256='fixture',candidate_signature='fixture',points=graph_points,
                        bins=[dict(id='graph',label='Graph fixture',set='taxonomy_genus',
                                   members=['a','b','island'],quality={})],
                        assembly_graph=dict(name='synthetic.gfa',source_sha256='fixture',gfa=gfa,
                                            mapped_contigs=['a','b','island']))
        graph_report.write_text(render_report(graph_data,'Graph'))
        page.goto(graph_report.as_uri())
        page.get_by_role('button',name='Graph fixture',exact=True).click()
        page.click('#showGraph')
        page.wait_for_function("document.querySelectorAll('#graphStage [data-segment]').length === 4")
        assert '2 disconnected components' in page.locator('#graphStatus').inner_text()
        routes=page.locator('#graphRouteList button')
        assert routes.count()==1
        assert routes.first.locator('strong').inner_text()=='a → tiny → b'
        routes.first.click()
        assert page.locator('#graphPathStatus').inner_text()=='a+ → tiny- → b+'
        assert page.locator('[data-graph-edge][stroke="#258bd2"]').count()==2
        assert page.locator('[data-segment="tiny"] [data-path-order]').text_content()=='2 ←'
        page.select_option('#graphRouteStart','a');page.select_option('#graphRouteEnd','island')
        assert page.locator('#graphRouteList button').count()==0
        assert 'separate components' in page.locator('#graphRouteSummary').inner_text()
        page.select_option('#graphRouteEnd','b');assert page.locator('#graphRouteList button').count()==1
        page.click('#graphPathClear')
        page.locator('[data-segment="a"] [data-segment-hit]').click()
        assert 'a+' in page.locator('#graphPathStatus').inner_text()
        assert page.locator('[data-next-segment="tiny"]').inner_text()=='tiny- · 1 bp'
        assert page.locator('[data-next-segment="island"]').count()==0
        page.locator('[data-segment="b"] [data-segment-hit]').click()
        assert 'not linked directly' in page.locator('#graphPathStatus').inner_text()
        assert 'Current path: a+' in page.locator('#graphPathStatus').inner_text()
        hit=page.locator('[data-segment="tiny"] [data-segment-hit]')
        box=hit.bounding_box()
        assert box['width']>=23 and box['height']>=27,box
        body=page.locator('[data-segment="tiny"] rect').first.bounding_box()
        assert float(page.locator('[data-segment="tiny"] rect').first.get_attribute('width'))==0.5
        assert body['width']<box['width']/3,(body,box)
        # Click away from the actual narrow bar, inside its transparent target.
        hit.click(position=dict(x=box['width']-3,y=box['height']/2))
        assert page.locator('#graphPathStatus').inner_text()=='a+ → tiny-'
        page.locator('[data-next-segment="b"]').click()
        assert page.locator('#graphPathStatus').inner_text()=='a+ → tiny- → b+'
        with page.expect_download() as download:
            page.click('#graphPathTsv')
        exported=Path(download.value.path()).read_text()
        assert '2\ttiny\t-\t0M\t1\t' in exported
        page.click('#graphPathReverse')
        assert page.locator('#graphPathStatus').inner_text()=='b- → tiny+ → a-'
        page.click('#graphPathUndo')
        assert page.locator('[data-next-segment="a"]').count()==1
        page.click('#graphPathClear')
        assert page.locator('#graphPathNext').is_hidden()
        page.locator('[data-segment="island"]').press('Enter')
        assert 'No unambiguous continuation' in page.locator('#graphPathNext').inner_text()
        assert not errors,errors
        browser.close()
print('Offline curation browser check passed: SCGs, PCA, survey, distinct/editable colours and graph route preview/selection/export.')
