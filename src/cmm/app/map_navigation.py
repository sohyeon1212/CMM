"""Mouse navigation for the flux-map canvas: wheel zoom, drag pan, and zoom-aware sizing.

The map figures come from :mod:`cmm.visualization` as static matplotlib figures, the same
ones written to reports, so their nodes, strokes and labels are sized in points. Zooming a
static figure only narrows the data limits: the network spreads out while every label stays
the size it was, which is unreadable on a dense map. This module is the interactive layer the
desktop app adds on top. It never changes how a figure is drawn for export.
"""

from __future__ import annotations

from matplotlib.collections import PathCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.text import Annotation, Text
from qtpy.QtCore import Qt

#: One wheel notch zooms by this factor about the cursor.
ZOOM_STEP = 1.25
#: How far in and out the view may go, relative to the full map.
MAX_ZOOM_IN = 30.0
MAX_ZOOM_OUT = 2.0
#: Clamp on the size multiplier applied to nodes, strokes and labels. Below 1 the drawing
#: shrinks with the map when zoomed out; the ceiling stops a deep zoom from turning one label
#: into a banner across the panel.
MIN_SCALE = 0.5
MAX_SCALE = 8.0
#: Absolute ceilings and floors after scaling, in points.
FONT_RANGE = (3.0, 22.0)
LINE_RANGE = (0.2, 28.0)
MARKER_RANGE = (1.0, 18.0)


def _clamp(value: float, bounds: tuple[float, float]) -> float:
    low, high = bounds
    return min(max(value, low), high)


class MapNavigator:
    """Wheel zoom about the cursor and drag pan on one axes, with sizes that follow the zoom.

    The view is held as a centre and one scale, data units per screen pixel, shared by both
    axes. Limits are derived from those and the axes' size on screen, so the map keeps an
    equal aspect while filling the whole panel, and the point under the cursor stays under it
    exactly while zooming. Matplotlib's own equal-aspect handling would do neither: it shrinks
    the axes to the map's shape, and re-centres limits it is given.

    Works alongside matplotlib's toolbar. Home, Back and Forward restore views pushed here; the
    toolbar's pan and zoom-to-rectangle modes, when switched on, take the mouse back, and the
    view they leave is fitted to the panel. Sizes follow the zoom whichever way it was set.
    """

    def __init__(self, canvas, toolbar, ax) -> None:
        self.canvas = canvas
        self.toolbar = toolbar
        self.ax = ax
        self._home = (ax.get_xlim(), ax.get_ylim())
        self._center: tuple[float, float] | None = None
        self._units_per_pixel = 1.0
        self._box_size: tuple[float, float] | None = None
        self._canvas_size: tuple[int, int] | None = None
        self._refits_left = 0
        self._moved = False
        self._applying = False
        self._sync_pending = False
        self._drag = None
        self._scale = 1.0
        ax.set_aspect("auto")
        self._sized = self._collect_sizes()
        # Zoomed in, the drawing runs to the edge of the axes and stops there. A light frame
        # makes that edge read as the window onto the map rather than a rendering fault.
        ax.add_patch(
            Rectangle(
                (0, 0),
                1,
                1,
                transform=ax.transAxes,
                fill=False,
                edgecolor="#d2dae4",
                linewidth=0.8,
                zorder=10,
                clip_on=False,
                in_layout=False,
            )
        )
        canvas.mpl_connect("scroll_event", self._on_scroll)
        canvas.mpl_connect("button_press_event", self._on_press)
        canvas.mpl_connect("motion_notify_event", self._on_motion)
        canvas.mpl_connect("button_release_event", self._on_release)
        canvas.mpl_connect("draw_event", self._on_draw)
        ax.callbacks.connect("xlim_changed", self._on_limits_changed)
        ax.callbacks.connect("ylim_changed", self._on_limits_changed)
        canvas.draw_idle()

    # -- sizing ------------------------------------------------------------------------------

    def _collect_sizes(self) -> list[tuple[str, object, object]]:
        """Remember each data artist's authored size, so every rescale starts from it."""

        sized: list[tuple[str, object, object]] = []
        data = self.ax.transData
        titles = (self.ax.title, self.ax._left_title, self.ax._right_title)
        for artist in self.ax.get_children():
            if artist in titles:
                continue
            if isinstance(artist, Annotation):
                # An annotation's layout extent includes its arrow, so left in the layout every
                # pan moved the axes box, which refitted the view, which moved it again.
                artist.set_in_layout(False)
                arrow = artist.arrow_patch
                if arrow is not None:
                    base = (arrow.get_linewidth(), arrow.get_mutation_scale())
                    sized.append(("arrow", arrow, base))
                    arrow.set_in_layout(False)
            if isinstance(artist, Text):
                # A caption pinned to the axes frame (the schematic's footnote) is page text,
                # not part of the drawing, and keeps its size.
                if artist.get_transform() != data or not artist.get_text():
                    continue
                sized.append(("text", artist, artist.get_fontsize()))
                # Labels panned past the frame would otherwise draw over the colour bar, and
                # count toward the layout, shrinking the map as they move.
                artist.set_clip_box(self.ax.bbox)
                artist.set_clip_on(True)
                artist.set_in_layout(False)
            elif isinstance(artist, Line2D):
                base = (artist.get_linewidth(), artist.get_markersize())
                sized.append(("line", artist, base))
                artist.set_in_layout(False)
            elif isinstance(artist, PathCollection):
                base = (artist.get_sizes().copy(), artist.get_linewidths())
                sized.append(("points", artist, base))
                artist.set_in_layout(False)
            elif isinstance(artist, Patch) and artist is not self.ax.patch:
                sized.append(("patch", artist, artist.get_linewidth()))
                artist.set_in_layout(False)
        return sized

    def _apply_scale(self) -> None:
        scale = _clamp(
            self._fit_units_per_pixel / self._units_per_pixel, (MIN_SCALE, MAX_SCALE)
        )
        if abs(scale - self._scale) < 1e-3:
            return
        self._scale = scale
        for kind, artist, base in self._sized:
            if kind == "text":
                artist.set_fontsize(_clamp(base * scale, FONT_RANGE))
            elif kind == "line":
                width, marker = base
                artist.set_linewidth(_clamp(width * scale, LINE_RANGE))
                artist.set_markersize(_clamp(marker * scale, MARKER_RANGE))
            elif kind == "patch":
                artist.set_linewidth(_clamp(base * scale, LINE_RANGE))
            elif kind == "arrow":
                width, mutation = base
                artist.set_linewidth(_clamp(width * scale, LINE_RANGE))
                artist.set_mutation_scale(_clamp(mutation * scale, (4.0, 80.0)))
            elif kind == "points":
                sizes, widths = base
                # Marker size is an area in points²; the diameter is what should track zoom.
                artist.set_sizes(sizes * scale**2)
                artist.set_linewidths(widths * scale)

    # -- view --------------------------------------------------------------------------------

    @property
    def _fit_units_per_pixel(self) -> float:
        """The scale that shows the whole map in the axes as they are now: zoom 1."""

        return self._fit(*self._home)[1]

    def _fit(self, xlim, ylim) -> tuple[tuple[float, float], float]:
        """Centre and units-per-pixel that show these limits whole on the current axes."""

        width, height = self.ax.bbox.width, self.ax.bbox.height
        center = ((xlim[0] + xlim[1]) / 2, (ylim[0] + ylim[1]) / 2)
        units = max(abs(xlim[1] - xlim[0]) / width, abs(ylim[1] - ylim[0]) / height)
        return center, units

    def _apply_view(self) -> None:
        """Set the limits for the held centre and scale, keeping each axis' direction."""

        width, height = self.ax.bbox.width, self.ax.bbox.height
        (cx, cy), units = self._center, self._units_per_pixel
        x_sign = 1 if self._home[0][1] >= self._home[0][0] else -1
        y_sign = (
            1 if self._home[1][1] >= self._home[1][0] else -1
        )  # Escher's y runs down
        half_x, half_y = units * width / 2, units * height / 2
        self._applying = True
        try:
            self.ax.set_xlim(cx - x_sign * half_x, cx + x_sign * half_x)
            self.ax.set_ylim(cy - y_sign * half_y, cy + y_sign * half_y)
        finally:
            self._applying = False
        self._apply_scale()

    def _read_view(self) -> None:
        """Take the centre and scale from the limits on screen, whoever set them last."""

        xlim, ylim = self.ax.get_xlim(), self.ax.get_ylim()
        self._center = ((xlim[0] + xlim[1]) / 2, (ylim[0] + ylim[1]) / 2)
        self._units_per_pixel = abs(xlim[1] - xlim[0]) / self.ax.bbox.width

    def _on_draw(self, _event) -> None:
        """Fit the view to the axes as laid out: first draw, resize, and toolbar views.

        Done after the draw because only then is the axes box final: the constrained layout
        re-solves it on every draw, and the toolbar's Home and Back restore an old box along
        with the old limits. The layout can also settle a fraction of a pixel differently on
        the draw after a refit, so the box is followed until it holds still, with at most a
        few refits per change so a layout that never settles cannot redraw forever.
        """

        size = (self.ax.bbox.width, self.ax.bbox.height)
        if size[0] <= 1 or size[1] <= 1:
            return
        canvas_size = (self.canvas.width(), self.canvas.height())
        if canvas_size != self._canvas_size:
            self._canvas_size = canvas_size
            self._refits_left = 3
        if (
            not self._sync_pending
            and self._box_size is not None
            and (
                self._refits_left <= 0
                or max(abs(a - b) for a, b in zip(size, self._box_size, strict=True))
                < 0.01
            )
        ):
            return
        self._refits_left -= 1
        self._box_size = size
        if self._sync_pending:
            # Limits the toolbar set (Home, Back, its own pan and zoom): keep what they show.
            self._sync_pending = False
            self._moved = True
            self._center, self._units_per_pixel = self._fit(
                self.ax.get_xlim(), self.ax.get_ylim()
            )
        elif not self._moved:
            self._center, self._units_per_pixel = self._fit(*self._home)
        self._apply_view()
        if not self._moved and self.toolbar is not None:
            # Home on the toolbar returns to the first entry of its view stack. Until the user
            # moves the map that entry is replaced on every refit: one pushed against the
            # first, provisional layout would bring back a view fitted to the wrong box.
            self.toolbar.update()
            self.toolbar.push_current()
        self.canvas.draw_idle()

    def _on_limits_changed(self, _ax) -> None:
        """Limits set by someone else, the toolbar: fit them at the next draw."""

        if self._applying or self._box_size is None:
            return
        self._sync_pending = True
        self._refits_left = 3
        self.canvas.draw_idle()

    # -- mouse -------------------------------------------------------------------------------

    def _toolbar_idle(self) -> bool:
        """True unless the toolbar's own pan or zoom-to-rectangle mode owns the mouse."""

        return self.toolbar is None or self.toolbar.mode == ""

    @staticmethod
    def _notches(event) -> float:
        """Wheel travel in notches. matplotlib's ``step`` is a pixel count on a trackpad.

        On macOS the Qt backend reports a trackpad's pixel delta as the step, often dozens per
        gesture, which would zoom by ``ZOOM_STEP`` to that power. Qt's angle delta is 120 per
        notch on a mouse wheel and a fraction of that per trackpad event, so both zoom evenly.
        """

        gui = getattr(event, "guiEvent", None)
        if gui is not None and hasattr(gui, "angleDelta"):
            return gui.angleDelta().y() / 120
        return float(event.step or 0)

    def _on_scroll(self, event) -> None:
        if self._box_size is None or event.x is None or not self._toolbar_idle():
            return
        if not self.ax.bbox.contains(event.x, event.y):
            return
        factor = ZOOM_STEP ** self._notches(event)
        self._read_view()
        zoom = self._fit_units_per_pixel / (self._units_per_pixel / factor)
        zoom = _clamp(zoom, (1 / MAX_ZOOM_OUT, MAX_ZOOM_IN))
        units = self._fit_units_per_pixel / zoom
        if abs(units - self._units_per_pixel) < 1e-12:
            return
        ratio = units / self._units_per_pixel
        px, py = self.ax.transData.inverted().transform((event.x, event.y))
        cx, cy = self._center
        # The data point under the cursor stays under it.
        self._center = (px + (cx - px) * ratio, py + (cy - py) * ratio)
        self._units_per_pixel = units
        self._moved = True
        self._apply_view()
        if self.toolbar is not None:
            self.toolbar.push_current()
        self.canvas.draw_idle()

    def _on_press(self, event) -> None:
        if self._box_size is None or event.button != 1 or event.x is None:
            return
        if not self._toolbar_idle() or not self.ax.bbox.contains(event.x, event.y):
            return
        self._read_view()
        self._drag = (event.x, event.y, self._center)
        self.canvas.setCursor(Qt.ClosedHandCursor)

    def _on_motion(self, event) -> None:
        if self._drag is None or event.x is None:
            return
        start_x, start_y, (cx, cy) = self._drag
        units = self._units_per_pixel
        x_sign = 1 if self._home[0][1] >= self._home[0][0] else -1
        y_sign = 1 if self._home[1][1] >= self._home[1][0] else -1
        self._center = (
            cx - x_sign * (event.x - start_x) * units,
            cy - y_sign * (event.y - start_y) * units,
        )
        self._moved = True
        self._apply_view()
        self.canvas.draw_idle()

    def _on_release(self, _event) -> None:
        if self._drag is None:
            return
        self._drag = None
        self.canvas.setCursor(Qt.ArrowCursor)
        if self.toolbar is not None:
            self.toolbar.push_current()
