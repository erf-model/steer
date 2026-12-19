"""Slices and line plots of a STEER plotfile, as a marimo notebook (docs: Plotting with Python).

    marimo edit tools/notebooks/steer_plot_marimo.py      (the controls redraw the pictures)
    marimo run  tools/notebooks/steer_plot_marimo.py      (the same as an app, code hidden)
    STEER_PLOTFILE=RUN python3 tools/notebooks/steer_plot_marimo.py      (runs every cell once, as a check)

The plotfile comes from the box at the top, or from the environment variable STEER_PLOTFILE. The pictures are
drawn by tools/steer_plot.py; this file holds the controls only. A request that is refused is shown as text
in place of the picture; with STEER_PLOT_SELFTEST set it stops the run instead (the self-test uses that).
"""
import marimo

__generated_with = "0.26.1"
app = marimo.App(width="medium")


@app.cell
def _():
    import os
    import sys

    import marimo as mo
    import matplotlib.pyplot as plt

    sys.dont_write_bytecode = True
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    import steer_plot

    def show(draw):
        """The figure draw() returns, closed so that redraws do not pile up; a refusal as text."""
        try:
            fig = draw()
        except (steer_plot.PlotError, ValueError, TypeError) as e:
            if os.environ.get("STEER_PLOT_SELFTEST"):
                raise
            return mo.md("**%s**" % e)
        plt.close(fig)
        return fig

    def number(text):
        """The number in a text box; None for an empty box."""
        return float(text) if text.strip() else None
    return mo, number, os, plt, show, steer_plot


@app.cell
def _(mo, os):
    path = mo.ui.text(value=os.environ.get("STEER_PLOTFILE", ""), label="Plotfile or run folder", full_width=True)
    others = mo.ui.text(value="", label="More runs for the line plots (separated by commas)", full_width=True)
    mo.vstack([mo.md("# STEER plots"), path, others])
    return others, path


@app.cell
def _(mo, os, path, steer_plot):
    if os.environ.get("STEER_PLOT_SELFTEST"):
        run = steer_plot.Run(path.value.strip())
    else:
        mo.stop(not path.value.strip(), mo.md("Give a plotfile or a run folder in the box above."))
        try:
            run = steer_plot.Run(path.value.strip())
        except steer_plot.PlotError as _e:
            mo.stop(True, mo.md("**%s**" % _e))
    mo.md("```\n%s\n```" % steer_plot.info(run))
    return (run,)


@app.cell
def _(mo, run):
    _names = run.variables()
    var = mo.ui.dropdown(options=_names, value="speed" if "speed" in _names else _names[0], label="Variable")
    cmap = mo.ui.dropdown(options=["default", "viridis", "magma", "cividis", "plasma", "RdBu_r", "PuOr", "twilight",
                                   "Greys"], value="default", label="Colormap")
    vmin = mo.ui.text(value="", label="Lowest colour (empty: from the data)")
    vmax = mo.ui.text(value="", label="Highest colour (empty: from the data)")
    mo.hstack([var, cmap, vmin, vmax], justify="start")
    return cmap, var, vmax, vmin


@app.cell
def _(cmap, number, vmax, vmin):
    def colours():
        """The colormap and limits of the controls, None where a control is left at its default."""
        return dict(cmap=None if cmap.value == "default" else cmap.value, vmin=number(vmin.value),
                    vmax=number(vmax.value))
    return (colours,)


@app.cell
def _(mo, run):
    _top = float(run.agl[:, :, -1].min())
    surface = mo.ui.radio(options=["above the ground", "absolute height", "model level"], value="above the ground",
                          label="Horizontal slice")
    height = mo.ui.text(value="%g" % min(80.0, 0.5 * _top), label="Height (m)")
    level = mo.ui.slider(start=0, stop=run.shape[2] - 1, step=1, value=0, label="Level")
    contours = mo.ui.checkbox(value=True, label="Terrain contours")
    mo.hstack([surface, height, level, contours], justify="start")
    return contours, height, level, surface


@app.cell
def _(height, level, number, surface):
    def where():
        """The surface of the controls, as the arguments of Run.at_height."""
        if surface.value == "model level":
            return dict(level=int(level.value))
        return dict(height=number(height.value), absolute=surface.value == "absolute height")
    return (where,)


@app.cell
def _(colours, contours, run, show, steer_plot, var, where):
    show(lambda: steer_plot.plot_xy(run, var.value, terrain_contours=contours.value, **where(), **colours())[0])
    return


@app.cell
def _(mo, run):
    plane = mo.ui.radio(options=["xz", "yz"], value="xz", label="Vertical slice")
    x0 = mo.ui.slider(start=float(run.x[0]), stop=float(run.x[-1]), step=float(run.dx[0]),
                      value=float(run.x[run.shape[0] // 2]), label="x (m)", show_value=True)
    y0 = mo.ui.slider(start=float(run.y[0]), stop=float(run.y[-1]), step=float(run.dx[1]),
                      value=float(run.y[run.shape[1] // 2]), label="y (m)", show_value=True)
    zmax = mo.ui.text(value="", label="Top of the picture in m (empty: the domain top)")
    mo.hstack([plane, x0, y0, zmax], justify="start")
    return plane, x0, y0, zmax


@app.cell
def _(colours, number, plane, run, show, steer_plot, var, x0, y0, zmax):
    show(lambda: steer_plot.plot_section(run, var.value, plane.value, y0.value if plane.value == "xz" else x0.value,
                                         zmax=number(zmax.value), **colours())[0])
    return


@app.cell
def _(mo, os, others, run, steer_plot):
    try:
        runs = [run] + [steer_plot.Run(_p.strip()) for _p in others.value.split(",") if _p.strip()]
        _out = mo.md("Line plots of %d run(s) at the x and y of the sliders above." % len(runs))
    except steer_plot.PlotError as _e:
        if os.environ.get("STEER_PLOT_SELFTEST"):
            raise
        runs = [run]
        _out = mo.md("**%s**" % _e)
    along = mo.ui.radio(options=["x", "y"], value="x", label="Line along")
    mo.vstack([_out, along])
    return along, runs


@app.cell
def _(along, number, plt, runs, show, steer_plot, var, where, x0, y0, zmax):
    def _both():
        fig, (a, b) = plt.subplots(1, 2, figsize=(11.0, 4.8), constrained_layout=True,
                                   gridspec_kw=dict(width_ratios=(1, 2)))
        try:
            steer_plot.plot_profile(runs, var.value, x0.value, y0.value, ax=a, zmax=number(zmax.value))
            steer_plot.plot_line(runs, var.value, along.value, y0.value if along.value == "x" else x0.value, ax=b,
                                 **where())
        except Exception:
            plt.close(fig)
            raise
        return fig

    show(_both)
    return


if __name__ == "__main__":
    app.run()
