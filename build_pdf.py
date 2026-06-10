#!/usr/bin/env python3
"""
Build Paper 2 manuscript PDF with inline figures.
Uses reportlab for reliable cross-platform PDF generation.
"""

import re
from pathlib import Path
from reportlab.lib.pagesizes import letter
from reportlab.lib.units import inch, mm
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_LEFT, TA_CENTER, TA_JUSTIFY
from reportlab.platypus import (
    SimpleDocTemplate, Paragraph, Spacer, Image, Table, TableStyle,
    PageBreak, KeepTogether, HRFlowable
)
from reportlab.lib.colors import black, grey, HexColor
from reportlab.platypus.tableofcontents import TableOfContents

BASE = Path("/Users/teo/Desktop/research/paper2")
MANUSCRIPT = BASE / "paper 2 manuscript.md"
FIGURES = BASE / "figures"
OUTPUT = BASE / "Spiro_2026_Paper2_complete.pdf"

# Page setup
PAGE_W, PAGE_H = letter
MARGIN = 1 * inch


def build_styles():
    """Create all paragraph styles."""
    ss = getSampleStyleSheet()

    styles = {
        'title': ParagraphStyle(
            'Title', parent=ss['Title'],
            fontSize=16, leading=20, spaceAfter=6,
            alignment=TA_CENTER, fontName='Times-Bold',
        ),
        'author': ParagraphStyle(
            'Author', parent=ss['Normal'],
            fontSize=11, leading=14, spaceAfter=2,
            alignment=TA_CENTER, fontName='Times-Roman',
        ),
        'affiliation': ParagraphStyle(
            'Affiliation', parent=ss['Normal'],
            fontSize=9, leading=12, spaceAfter=12,
            alignment=TA_CENTER, fontName='Times-Italic',
        ),
        'h1': ParagraphStyle(
            'H1', parent=ss['Heading1'],
            fontSize=14, leading=18, spaceBefore=18, spaceAfter=8,
            fontName='Times-Bold',
        ),
        'h2': ParagraphStyle(
            'H2', parent=ss['Heading2'],
            fontSize=12, leading=16, spaceBefore=14, spaceAfter=6,
            fontName='Times-Bold',
        ),
        'h3': ParagraphStyle(
            'H3', parent=ss['Heading3'],
            fontSize=11, leading=14, spaceBefore=10, spaceAfter=4,
            fontName='Times-BoldItalic',
        ),
        'body': ParagraphStyle(
            'Body', parent=ss['Normal'],
            fontSize=10, leading=13, spaceAfter=6,
            alignment=TA_JUSTIFY, fontName='Times-Roman',
            firstLineIndent=0,
        ),
        'body_indent': ParagraphStyle(
            'BodyIndent', parent=ss['Normal'],
            fontSize=10, leading=13, spaceAfter=6,
            alignment=TA_JUSTIFY, fontName='Times-Roman',
            firstLineIndent=20,
        ),
        'abstract': ParagraphStyle(
            'Abstract', parent=ss['Normal'],
            fontSize=9.5, leading=12.5, spaceAfter=6,
            alignment=TA_JUSTIFY, fontName='Times-Roman',
            leftIndent=20, rightIndent=20,
        ),
        'keywords': ParagraphStyle(
            'Keywords', parent=ss['Normal'],
            fontSize=9, leading=12, spaceAfter=12,
            fontName='Times-Italic',
            leftIndent=20, rightIndent=20,
        ),
        'ref': ParagraphStyle(
            'Reference', parent=ss['Normal'],
            fontSize=8.5, leading=11, spaceAfter=3,
            fontName='Times-Roman',
            leftIndent=20, firstLineIndent=-20,
        ),
        'table_cell': ParagraphStyle(
            'TableCell', parent=ss['Normal'],
            fontSize=8, leading=10, fontName='Times-Roman',
        ),
        'table_header': ParagraphStyle(
            'TableHeader', parent=ss['Normal'],
            fontSize=8, leading=10, fontName='Times-Bold',
        ),
        'caption': ParagraphStyle(
            'Caption', parent=ss['Normal'],
            fontSize=9, leading=12, spaceAfter=12, spaceBefore=6,
            fontName='Times-Roman', alignment=TA_JUSTIFY,
        ),
        'supp': ParagraphStyle(
            'Supp', parent=ss['Normal'],
            fontSize=9, leading=12, spaceAfter=4,
            fontName='Times-Roman',
        ),
    }
    return styles


def clean_md(text):
    """Convert markdown formatting to reportlab XML tags."""
    # Bold
    text = re.sub(r'\*\*(.+?)\*\*', r'<b>\1</b>', text)
    # Italic
    text = re.sub(r'\*(.+?)\*', r'<i>\1</i>', text)
    # Superscript (^text^)
    text = re.sub(r'\^(\d+)\^', r'<super>\1</super>', text)
    # Remove --- (horizontal rules)
    text = text.replace('---', '')
    # Fix special chars for XML
    text = text.replace('&', '&amp;')
    # Fix common issues
    text = text.replace('<b>&amp;', '<b>&')
    text = text.replace('&amp;amp;', '&amp;')
    return text


def parse_table(lines):
    """Parse markdown table into list of lists."""
    rows = []
    for line in lines:
        line = line.strip()
        if line.startswith('|') and not all(c in '|-: ' for c in line):
            cells = [c.strip() for c in line.split('|')[1:-1]]
            rows.append(cells)
    return rows


def make_table_flowable(rows, styles):
    """Convert parsed table to reportlab Table."""
    if not rows:
        return None

    # Header row
    header = rows[0]
    data_rows = rows[1:]

    table_data = []
    # Header
    table_data.append([Paragraph(clean_md(c), styles['table_header']) for c in header])
    # Data
    for row in data_rows:
        table_data.append([Paragraph(clean_md(c), styles['table_cell']) for c in row])

    n_cols = len(header)
    col_width = (PAGE_W - 2 * MARGIN) / n_cols

    t = Table(table_data, colWidths=[col_width] * n_cols)
    t.setStyle(TableStyle([
        ('BACKGROUND', (0, 0), (-1, 0), HexColor('#E8E8E8')),
        ('FONTSIZE', (0, 0), (-1, -1), 8),
        ('GRID', (0, 0), (-1, -1), 0.5, grey),
        ('VALIGN', (0, 0), (-1, -1), 'TOP'),
        ('TOPPADDING', (0, 0), (-1, -1), 3),
        ('BOTTOMPADDING', (0, 0), (-1, -1), 3),
    ]))
    return t


def figure_insert_point(text):
    """Determine where to insert each figure based on first reference."""
    fig_positions = {}
    for i in range(1, 7):
        patterns = [f'Fig. {i}', f'Figure {i}', f'(Fig. {i}']
        for pat in patterns:
            pos = text.find(pat)
            if pos >= 0:
                fig_positions[i] = pos
                break
    return fig_positions


def build_document():
    """Main document builder."""
    styles = build_styles()

    doc = SimpleDocTemplate(
        str(OUTPUT),
        pagesize=letter,
        leftMargin=MARGIN, rightMargin=MARGIN,
        topMargin=0.8 * inch, bottomMargin=0.8 * inch,
        title="Negative feedback loop architecture as a modular predictor of cancer vulnerability",
        author="Theodor Spiro",
    )

    story = []

    # Read manuscript
    with open(MANUSCRIPT) as f:
        md_text = f.read()

    # Split into sections
    lines = md_text.split('\n')

    # Track state
    in_abstract = False
    in_table = False
    table_lines = []
    in_references = False
    in_supp = False
    in_figure_legends = False
    figure_legends = {}
    current_fig_num = None
    figures_inserted = set()

    # Figure files mapping
    fig_files = {
        1: FIGURES / "fig1_pipeline.png",
        2: FIGURES / "fig2_enrichment.png",
        3: FIGURES / "fig3_modularity.png",
        4: FIGURES / "fig4_evolution.png",
        5: FIGURES / "fig5_authority.png",
        6: FIGURES / "fig6_eigenspace.png",
    }

    # Collect figure legends first
    legend_section = md_text[md_text.find('## Figure Legends'):]
    for m in re.finditer(r'\*\*Figure (\d)\. (.+?)\*\*(.+?)(?=\*\*Figure|\*\*Supplementary|$)', legend_section, re.DOTALL):
        fig_num = int(m.group(1))
        fig_title = m.group(2).strip()
        fig_desc = m.group(3).strip().replace('\n', ' ')
        figure_legends[fig_num] = f"<b>Figure {fig_num}.</b> <b>{fig_title}</b> {fig_desc}"

    # Process lines
    i = 0
    while i < len(lines):
        line = lines[i]
        stripped = line.strip()

        # Skip figure legends section (we handle separately)
        if stripped.startswith('## Figure Legends'):
            in_figure_legends = True
            i += 1
            continue
        if in_figure_legends:
            i += 1
            continue

        # Detect sections
        if stripped.startswith('# ') and not stripped.startswith('## '):
            # Title
            title = stripped[2:].strip()
            story.append(Spacer(1, 0.5 * inch))
            story.append(Paragraph(clean_md(title), styles['title']))
            story.append(Spacer(1, 6))
            story.append(Paragraph('Theodor Spiro', styles['author']))
            story.append(Paragraph('<i>Independent Researcher</i>', styles['affiliation']))
            story.append(Paragraph('Correspondence: theospirin@gmail.com', styles['affiliation']))
            story.append(HRFlowable(width="80%", thickness=1, color=grey))
            i += 1
            # Skip author lines
            while i < len(lines) and not lines[i].strip().startswith('## '):
                if 'Correspondence' in lines[i] or 'Independent' in lines[i] or lines[i].strip() in ['', '---']:
                    i += 1
                    continue
                i += 1
            continue

        # H1 (##)
        if stripped.startswith('## ') and not stripped.startswith('### '):
            heading = stripped[3:].strip()
            if heading == 'Abstract':
                in_abstract = True
                story.append(Paragraph('<b>Abstract</b>', styles['h1']))
                i += 1
                continue
            elif heading == 'References':
                in_references = True
                story.append(PageBreak())
                story.append(Paragraph('References', styles['h1']))
                i += 1
                continue
            elif heading == 'Supplementary Tables':
                in_supp = True
                in_references = False
                story.append(Spacer(1, 12))
                story.append(Paragraph('Supplementary Tables', styles['h1']))
                i += 1
                continue
            else:
                in_abstract = False
                in_references = False
                story.append(Paragraph(clean_md(heading), styles['h1']))
                i += 1
                continue

        # H2 (###)
        if stripped.startswith('### ') and not stripped.startswith('#### '):
            heading = stripped[4:].strip()
            story.append(Paragraph(clean_md(heading), styles['h2']))
            i += 1
            continue

        # H3 (####)
        if stripped.startswith('#### '):
            heading = stripped[5:].strip()
            story.append(Paragraph(clean_md(heading), styles['h3']))
            i += 1
            continue

        # Tables
        if stripped.startswith('|') and not in_table:
            in_table = True
            table_lines = [stripped]
            i += 1
            continue
        elif in_table:
            if stripped.startswith('|'):
                table_lines.append(stripped)
                i += 1
                continue
            else:
                # End of table
                in_table = False
                parsed = parse_table(table_lines)
                if parsed:
                    t = make_table_flowable(parsed, styles)
                    if t:
                        story.append(Spacer(1, 6))
                        story.append(t)
                        story.append(Spacer(1, 6))
                table_lines = []
                continue

        # Empty lines
        if not stripped:
            i += 1
            continue

        # Horizontal rules
        if stripped == '---':
            story.append(HRFlowable(width="60%", thickness=0.5, color=grey))
            i += 1
            continue

        # Keywords line
        if stripped.startswith('**Keywords:**') or stripped.startswith('Keywords:'):
            in_abstract = False
            text = clean_md(stripped)
            story.append(Paragraph(text, styles['keywords']))
            story.append(HRFlowable(width="60%", thickness=0.5, color=grey))
            i += 1
            continue

        # Supplementary table entries
        if in_supp and stripped.startswith('**Table'):
            story.append(Paragraph(clean_md(stripped), styles['supp']))
            i += 1
            continue

        # References
        if in_references and stripped and not stripped.startswith('#'):
            story.append(Paragraph(clean_md(stripped), styles['ref']))
            i += 1
            continue

        # Regular paragraph
        para_text = stripped
        # Collect multi-line paragraphs
        while i + 1 < len(lines) and lines[i + 1].strip() and \
              not lines[i + 1].strip().startswith('#') and \
              not lines[i + 1].strip().startswith('|') and \
              not lines[i + 1].strip().startswith('---') and \
              not lines[i + 1].strip().startswith('**Table') and \
              not lines[i + 1].strip().startswith('**Figure'):
            i += 1
            para_text += ' ' + lines[i].strip()

        text = clean_md(para_text)

        if in_abstract:
            story.append(Paragraph(text, styles['abstract']))
        else:
            story.append(Paragraph(text, styles['body']))

        # Check if we should insert a figure after this paragraph
        for fig_num in range(1, 7):
            if fig_num not in figures_inserted:
                ref_patterns = [f'Fig. {fig_num}', f'Figure {fig_num}', f'(Fig. {fig_num}']
                if any(pat in para_text for pat in ref_patterns):
                    # Insert figure
                    fig_file = fig_files.get(fig_num)
                    if fig_file and fig_file.exists():
                        story.append(Spacer(1, 12))
                        img = Image(str(fig_file), width=6.0 * inch, height=4.5 * inch)
                        img.hAlign = 'CENTER'
                        story.append(img)
                        if fig_num in figure_legends:
                            story.append(Paragraph(clean_md(figure_legends[fig_num]), styles['caption']))
                        story.append(Spacer(1, 6))
                        figures_inserted.add(fig_num)

        i += 1

    # Add any remaining figures at the end
    for fig_num in range(1, 7):
        if fig_num not in figures_inserted:
            fig_file = fig_files.get(fig_num)
            if fig_file and fig_file.exists():
                story.append(PageBreak())
                img = Image(str(fig_file), width=6.0 * inch, height=4.5 * inch)
                img.hAlign = 'CENTER'
                story.append(img)
                if fig_num in figure_legends:
                    story.append(Paragraph(clean_md(figure_legends[fig_num]), styles['caption']))

    # Build
    doc.build(story)
    print(f"PDF generated: {OUTPUT}")
    print(f"  Size: {OUTPUT.stat().st_size / 1024:.0f} KB")


if __name__ == '__main__':
    build_document()
