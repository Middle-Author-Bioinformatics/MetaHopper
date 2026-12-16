"""Check the built PDF's front matter before publishing it."""
import argparse

from pypdf import PdfReader


def check_manual(path):
    pdf = PdfReader(path)
    if not 3 <= len(pdf.pages) <= 50:
        raise ValueError('Expected a cover, contents and body, within 50 pages')
    cover, contents, body = [page.extract_text() or '' for page in pdf.pages[:3]]
    if 'MetaHopper' not in cover or 'User Manual' not in cover:
        raise ValueError('Cover title is missing')
    if 'Contents' in cover or 'Getting started' in cover:
        raise ValueError('Cover overlaps the contents or opening chapter')
    if 'Contents' not in contents:
        raise ValueError('Contents must begin on its own page after the cover')
    if 'Use the shared installation' in contents:
        raise ValueError('Contents overlaps the opening chapter')
    if 'Getting started' not in body or 'Use the shared installation' not in body:
        raise ValueError('Opening chapter must begin after the contents page')
    print(f'PDF layout checked: {len(pdf.pages)} pages; separate cover, contents and body')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pdf')
    args = parser.parse_args()
    check_manual(args.pdf)
