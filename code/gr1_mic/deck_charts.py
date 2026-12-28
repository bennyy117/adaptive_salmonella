"""Minimalist monochrome + muted-accent native PowerPoint chart helpers for deck 129."""
from pptx.chart.data import CategoryChartData, XyChartData
from pptx.dml.color import RGBColor
from pptx.enum.chart import XL_CHART_TYPE, XL_LABEL_POSITION, XL_LEGEND_POSITION, XL_MARKER_STYLE
from pptx.oxml import parse_xml
from pptx.oxml.ns import nsdecls
from pptx.util import Inches, Pt

FONT = "Helvetica Neue"
C_DARK = RGBColor(0x1A, 0x1A, 0x1A)
C_MID = RGBColor(0x66, 0x66, 0x66)
C_LIGHT = RGBColor(0xAD, 0xAD, 0xAD)
C_ACCENT = RGBColor(0xB8, 0x3A, 0x2D)  # muted terracotta highlight
C_TEAL = RGBColor(0x2B, 0x6C, 0x7A)    # muted slate teal
C_GRID = RGBColor(0xE2, 0xE2, 0xE2)


def _style_axis(ax, font_pt=11, num_fmt=None, max_val=None, min_val=None, grid=False):
    ax.tick_labels.font.name = FONT
    ax.tick_labels.font.size = Pt(font_pt)
    ax.tick_labels.font.color.rgb = C_DARK
    if num_fmt:
        ax.tick_labels.number_format = num_fmt
    if max_val is not None:
        ax.maximum_scale = max_val
    if min_val is not None:
        ax.minimum_scale = min_val
    ax.has_major_gridlines = grid
    if grid:
        ax.major_gridlines.format.line.color.rgb = C_GRID
        ax.major_gridlines.format.line.width = Pt(0.75)
    ax.format.line.color.rgb = C_MID
    ax.format.line.width = Pt(0.75)


def add_xy_line_chart(slide, left, top, width, height, title, x_vals, y_vals,
                      x_title=None, y_title=None, x_min=None, x_max=None, y_max=None):
    data = XyChartData()
    s = data.add_series(title)
    for x, y in zip(x_vals, y_vals):
        s.add_data_point(x, y)
    ch = slide.shapes.add_chart(
        XL_CHART_TYPE.XY_SCATTER_LINES, Inches(left), Inches(top), Inches(width), Inches(height), data
    ).chart
    ch.has_legend = False
    ch.has_title = True
    ch.chart_title.text_frame.text = title
    for p in ch.chart_title.text_frame.paragraphs:
        p.font.name = FONT
        p.font.size = Pt(13)
        p.font.bold = True
        p.font.color.rgb = C_DARK

    ser = ch.series[0]
    ser.format.line.color.rgb = C_DARK
    ser.format.line.width = Pt(2.25)
    ser.marker.style = XL_MARKER_STYLE.CIRCLE
    ser.marker.size = 8
    ser.marker.format.fill.solid()
    ser.marker.format.fill.fore_color.rgb = C_ACCENT
    ser.marker.format.line.color.rgb = C_DARK

    # Native OOXML data labels on XY scatter series (offset first two close points cleanly)
    _off = (
        '<c:numFmt formatCode="0.00" sourceLinked="0"/>'
        '<c:showLegendKey val="0"/><c:showVal val="1"/>'
        '<c:showCatName val="0"/><c:showSerName val="0"/>'
        '<c:showPercent val="0"/><c:showBubbleSize val="0"/>'
    )
    dlbls = parse_xml(
        f'<c:dLbls {nsdecls("c")}>'
        f'  <c:dLbl><c:idx val="0"/><c:dLblPos val="l"/>{_off}</c:dLbl>'
        f'  <c:dLbl><c:idx val="1"/><c:dLblPos val="r"/>{_off}</c:dLbl>'
        f'  <c:dLblPos val="t"/>{_off}'
        f'</c:dLbls>'
    )
    ser._element.append(dlbls)

    _style_axis(ch.category_axis, 11, "0.00", x_max, x_min, grid=False)
    _style_axis(ch.value_axis, 11, "0.0", y_max, 0.0, grid=True)
    if x_title:
        ch.category_axis.has_title = True
        ch.category_axis.axis_title.text_frame.text = x_title
        ch.category_axis.axis_title.text_frame.paragraphs[0].font.name = FONT
        ch.category_axis.axis_title.text_frame.paragraphs[0].font.size = Pt(11)
        ch.category_axis.axis_title.text_frame.paragraphs[0].font.color.rgb = C_MID
    if y_title:
        ch.value_axis.has_title = True
        ch.value_axis.axis_title.text_frame.text = y_title
        ch.value_axis.axis_title.text_frame.paragraphs[0].font.name = FONT
        ch.value_axis.axis_title.text_frame.paragraphs[0].font.size = Pt(11)
        ch.value_axis.axis_title.text_frame.paragraphs[0].font.color.rgb = C_MID
    return ch


def add_column_chart(slide, left, top, width, height, title, categories, series_list,
                     colors=None, y_max=None, y_min=0.0, num_fmt="0.0", data_label_fmt="0.0",
                     show_legend=True, horizontal=False, per_bar_colors=None):
    data = CategoryChartData()
    data.categories = categories
    for name, vals in series_list:
        data.add_series(name, vals)
    ctype = XL_CHART_TYPE.BAR_CLUSTERED if horizontal else XL_CHART_TYPE.COLUMN_CLUSTERED
    ch = slide.shapes.add_chart(
        ctype, Inches(left), Inches(top), Inches(width), Inches(height), data
    ).chart

    ch.has_title = True
    ch.chart_title.text_frame.text = title
    for p in ch.chart_title.text_frame.paragraphs:
        p.font.name = FONT
        p.font.size = Pt(13)
        p.font.bold = True
        p.font.color.rgb = C_DARK

    ch.has_legend = show_legend and len(series_list) > 1
    if ch.has_legend:
        ch.legend.position = XL_LEGEND_POSITION.BOTTOM
        ch.legend.include_in_layout = False
        ch.legend.font.name = FONT
        ch.legend.font.size = Pt(11)
        ch.legend.font.color.rgb = C_DARK

    palette = colors or [C_DARK, C_MID, C_ACCENT, C_TEAL]
    for i, ser in enumerate(ch.series):
        ser.format.fill.solid()
        ser.format.fill.fore_color.rgb = palette[i % len(palette)]
        ser.format.line.fill.background()
        if per_bar_colors and i == 0:
            for idx, col in enumerate(per_bar_colors):
                pt = ser.points[idx]
                pt.format.fill.solid()
                pt.format.fill.fore_color.rgb = col

    plot = ch.plots[0]
    plot.gap_width = 80
    plot.has_data_labels = True
    dl = plot.data_labels
    dl.font.name = FONT
    dl.font.size = Pt(10 if len(series_list) >= 3 else 11)
    dl.font.color.rgb = C_DARK
    dl.number_format = data_label_fmt
    dl.position = XL_LABEL_POSITION.OUTSIDE_END

    _style_axis(ch.category_axis, 11, grid=False)
    _style_axis(ch.value_axis, 11, num_fmt, y_max, y_min, grid=True)
    return ch
