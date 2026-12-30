"""Panel alignment check run before a figure is saved."""
from pathlib import Path

HERE = Path(__file__).resolve().parent
from audit_panel_alignment import require_matplotlib_panel_alignment

def check(fig, number, axes, rows, columns=()):
    stem = HERE / 'qa' / f'figure{number}.alignment'
    stem.parent.mkdir(exist_ok=True)
    assert set(axes.values()) == set(fig.axes)
    return require_matplotlib_panel_alignment(
        fig, panel_ids={ax:k for k,ax in axes.items()},
        row_groups=rows, column_groups=columns,
        json_out=str(stem)+'.json', overlay_svg=str(stem)+'.svg',
        tolerance_pt=1.5, gutter_tolerance_pt=1.5, strict=True)
