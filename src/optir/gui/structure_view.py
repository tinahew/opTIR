"""RNA secondary structure visualization widget.

Draws a 2-D stem-loop representation of an RNA secondary structure.
Bases are shown as coloured bold letters (no circles), connected by
backbone and base-pair lines.

Layout is computed by ViennaRNA's professional NAVIEW algorithm
(via RNA.svg_rna_plot) to produce clear, publication-quality
stem-loop diagrams.
"""

from __future__ import annotations

import logging
import os
import re
import tempfile

from PySide6.QtCore import QPointF, Qt, Signal
from PySide6.QtGui import (
    QColor,
    QFont,
    QFontMetricsF,
    QPainter,
    QPen,
    QPaintEvent,
    QResizeEvent,
)
from PySide6.QtWidgets import QWidget

logger = logging.getLogger(__name__)

# Try to import ViennaRNA for layout
_VIENNA_AVAILABLE = False
try:
    import RNA as _vienna_rna

    _VIENNA_AVAILABLE = True
except ImportError:
    _vienna_rna = None  # type: ignore

# Base colours inspired by standard RNA diagrams
_BASE_COLORS: dict[str, QColor] = {
    "A": QColor("#E53935"),  # red
    "U": QColor("#8E24AA"),  # purple
    "G": QColor("#FB8C00"),  # orange/amber
    "C": QColor("#00ACC1"),  # cyan
}

_BACKBONE_COLOR = QColor("#999999")
_PAIR_COLOR = QColor("#1E88E5")
_BG_COLOR = QColor("#FAFAFA")

# Hover highlight: underline the letter
_HOVER_COLOR = QColor("#000000")


def _pairs_to_dot_bracket(n: int, pairs: list[tuple[int, int]]) -> str:
    """Convert a list of 0-based pairs to dot-bracket notation."""
    db = ["."] * n
    for i, j in pairs:
        db[i] = "("
        db[j] = ")"
    return "".join(db)


def _parse_vienna_svg_coords(svg_text: str) -> list[tuple[float, float]] | None:
    """Extract base coordinates from a ViennaRNA SVG file.

    ViennaRNA appends a JavaScript block at the end of the SVG:
        const coords = [
            { x: 92.500, y: 18.500 },
            ...
        ];

    Returns a list of (x, y) tuples in SVG local coordinates, or None
    if parsing fails.
    """
    match = re.search(r"const\s+coords\s*=\s*\[(.*?)\];", svg_text, re.DOTALL)
    if not match:
        return None

    coords_text = match.group(1)
    # Match { x: 92.500, y: 18.500 }  (whitespace-tolerant)
    pairs = re.findall(
        r"\{\s*x:\s*([+-]?\d+\.?\d*),\s*y:\s*([+-]?\d+\.?\d*)\s*\}",
        coords_text,
    )
    if not pairs:
        return None

    return [(float(x), float(y)) for x, y in pairs]


class RNAStructureWidget(QWidget):
    """Widget that renders an RNA secondary structure.

    Signals:
        baseHovered: Emitted with (index, base_char) when the mouse
            hovers over a base.
    """

    baseHovered = Signal(int, str)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._sequence: str = ""
        self._pairs: list[tuple[int, int]] = []
        self._raw_coords: list[QPointF] = []  # layout coords (centred at origin)
        self._coords: list[QPointF] = []      # widget coords (scaled)
        self._base_radius: float = 8.0  # hover detection radius only
        self._margin: float = 30.0
        self._hover_index: int = -1
        self._layout_error: str = ""

        self.setMinimumSize(400, 400)
        from PySide6.QtWidgets import QSizePolicy
        self.setSizePolicy(
            QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding
        )
        self.setMouseTracking(True)

    def set_structure(
        self, sequence: str, pairs: list[tuple[int, int]]
    ) -> None:
        """Set the RNA sequence and base pairs, then trigger repaint."""
        self._sequence = sequence.upper().replace("T", "U")
        self._pairs = list(pairs)
        self._layout_error = ""
        self._compute_layout()
        self._update_scaled_coords()
        self.update()

    def clear(self) -> None:
        """Clear the structure and repaint."""
        self._sequence = ""
        self._pairs = []
        self._raw_coords = []
        self._coords = []
        self._layout_error = ""
        self.update()

    # ------------------------------------------------------------------ #
    # Layout: ViennaRNA NAVIEW via svg_rna_plot
    # ------------------------------------------------------------------ #

    def _compute_layout(self) -> None:
        """Compute 2-D coordinates for each base using ViennaRNA.

        Falls back to a simple horizontal line if ViennaRNA is not
        available or if the structure has no base pairs.
        """
        n = len(self._sequence)
        if n == 0:
            self._raw_coords = []
            return

        # No pairs -> straight horizontal line
        if not self._pairs:
            step = 28.0
            x = [float(i) * step for i in range(n)]
            cx = sum(x) / n
            for i in range(n):
                x[i] -= cx
            self._raw_coords = [QPointF(xi, 0.0) for xi in x]
            return

        if not _VIENNA_AVAILABLE or _vienna_rna is None:
            self._layout_error = "ViennaRNA not available for layout"
            logger.warning(self._layout_error)
            # Fallback: simple horizontal line
            step = 28.0
            x = [float(i) * step for i in range(n)]
            cx = sum(x) / n
            for i in range(n):
                x[i] -= cx
            self._raw_coords = [QPointF(xi, 0.0) for xi in x]
            return

        # Convert pairs to dot-bracket notation
        dot_bracket = _pairs_to_dot_bracket(n, self._pairs)

        # Generate a temporary SVG file with ViennaRNA
        temp_path = ""
        try:
            with tempfile.NamedTemporaryFile(
                suffix=".svg", delete=False, mode="w", encoding="utf-8"
            ) as f:
                temp_path = f.name

            ret = _vienna_rna.svg_rna_plot(
                self._sequence, dot_bracket, temp_path
            )
            if ret != 1:
                self._layout_error = "ViennaRNA svg_rna_plot failed"
                logger.warning(self._layout_error)
                self._raw_coords = []
                return

            with open(temp_path, "r", encoding="utf-8") as f:
                svg_text = f.read()

            coords = _parse_vienna_svg_coords(svg_text)
            if coords is None or len(coords) != n:
                self._layout_error = "Failed to parse ViennaRNA SVG coordinates"
                logger.warning(
                    f"{self._layout_error} (got {len(coords) if coords else 0} coords, expected {n})"
                )
                self._raw_coords = []
                return

            # Centre at origin (flip y because QPainter y grows downward)
            xs = [c[0] for c in coords]
            ys = [c[1] for c in coords]
            cx = sum(xs) / n
            cy = sum(ys) / n
            self._raw_coords = [
                QPointF(x - cx, -(y - cy)) for x, y in coords
            ]

        except Exception as exc:
            self._layout_error = f"Layout error: {exc}"
            logger.exception(self._layout_error)
            self._raw_coords = []
        finally:
            if temp_path and os.path.exists(temp_path):
                try:
                    os.unlink(temp_path)
                except OSError:
                    pass

    def _update_scaled_coords(self) -> None:
        """Map raw layout coordinates to the widget's drawing area."""
        if not self._raw_coords:
            self._coords = []
            return

        min_x = min(c.x() for c in self._raw_coords)
        max_x = max(c.x() for c in self._raw_coords)
        min_y = min(c.y() for c in self._raw_coords)
        max_y = max(c.y() for c in self._raw_coords)

        raw_w = max(1.0, max_x - min_x)
        raw_h = max(1.0, max_y - min_y)

        avail_w = self.width() - 2 * self._margin
        avail_h = self.height() - 2 * self._margin

        scale = min(avail_w / raw_w, avail_h / raw_h) * 0.78

        offset_x = (self.width() - raw_w * scale) / 2 - min_x * scale
        offset_y = (self.height() - raw_h * scale) / 2 - min_y * scale

        self._coords = [
            QPointF(rc.x() * scale + offset_x, rc.y() * scale + offset_y)
            for rc in self._raw_coords
        ]

    def resizeEvent(self, event: QResizeEvent) -> None:
        self._update_scaled_coords()
        super().resizeEvent(event)

    # ------------------------------------------------------------------ #
    # Painting
    # ------------------------------------------------------------------ #

    def paintEvent(self, event: QPaintEvent) -> None:
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.fillRect(self.rect(), _BG_COLOR)

        n = len(self._sequence)
        if n == 0 or len(self._coords) != n:
            if not self._sequence:
                painter.setPen(QPen(QColor("#999999")))
                font = QFont("Segoe UI", 11)
                painter.setFont(font)
                painter.drawText(
                    self.rect(),
                    Qt.AlignmentFlag.AlignCenter,
                    "Select a candidate to view structure",
                )
            elif self._layout_error:
                painter.setPen(QPen(QColor("#C62828")))
                font = QFont("Segoe UI", 11)
                painter.setFont(font)
                painter.drawText(
                    self.rect(),
                    Qt.AlignmentFlag.AlignCenter,
                    f"Structure layout failed:\n{self._layout_error}",
                )
            painter.end()
            return

        # 1. Draw backbone
        backbone_pen = QPen(_BACKBONE_COLOR)
        backbone_pen.setWidthF(1.0)
        painter.setPen(backbone_pen)
        for i in range(n - 1):
            painter.drawLine(self._coords[i], self._coords[i + 1])

        # 2. Draw base-pair connections (thin dashed)
        pair_pen = QPen(_PAIR_COLOR)
        pair_pen.setWidthF(0.8)
        pair_pen.setStyle(Qt.PenStyle.DashLine)
        painter.setPen(pair_pen)
        for i, j in self._pairs:
            painter.drawLine(self._coords[i], self._coords[j])

        # 3. Draw bases as coloured bold letters (no circles)
        font = QFont("Segoe UI", 8, QFont.Weight.Bold)
        painter.setFont(font)
        fm = QFontMetricsF(font)

        for idx, (coord, base) in enumerate(zip(self._coords, self._sequence)):
            colour = _BASE_COLORS.get(base, QColor("#888888"))

            if idx == self._hover_index:
                # Hover: draw letter with underline highlight
                painter.setPen(QPen(_HOVER_COLOR, 1.0))
            else:
                painter.setPen(QPen(colour))

            text = base
            text_rect = fm.boundingRect(text)
            text_x = coord.x() - text_rect.width() / 2
            text_y = coord.y() + text_rect.height() / 2 - fm.descent() / 2
            painter.drawText(int(text_x), int(text_y), text)

            if idx == self._hover_index:
                # Draw a small underline for hover feedback
                ul_y = int(text_y + 2)
                painter.drawLine(
                    int(text_x), ul_y,
                    int(text_x + text_rect.width()), ul_y,
                )

        # 4. Legend (circles instead of boxes)
        self._draw_legend(painter)
        painter.end()

    def _draw_legend(self, painter: QPainter) -> None:
        """Draw a small colour legend in the bottom-left corner."""
        legend_x = 14
        legend_y = self.height() - 14
        gap = 2
        font = QFont("Segoe UI", 8, QFont.Weight.Bold)
        painter.setFont(font)
        fm = QFontMetricsF(font)

        n_bases = len(_BASE_COLORS)
        for idx, (base, colour) in enumerate(_BASE_COLORS.items()):
            # Draw from bottom up: C at bottom, A at top
            row = n_bases - 1 - idx
            y = legend_y - row * (fm.height() + gap)
            painter.setPen(QPen(colour))
            painter.drawText(int(legend_x), int(y), f"{base} = {base}")

    # ------------------------------------------------------------------ #
    # Mouse interaction
    # ------------------------------------------------------------------ #

    def mouseMoveEvent(self, event) -> None:
        pos = event.pos()
        prev_hover = self._hover_index
        self._hover_index = -1

        for idx, coord in enumerate(self._coords):
            dx = pos.x() - coord.x()
            dy = pos.y() - coord.y()
            if dx * dx + dy * dy <= self._base_radius * self._base_radius:
                self._hover_index = idx
                if self._sequence:
                    self.baseHovered.emit(idx, self._sequence[idx])
                break

        if self._hover_index != prev_hover:
            self.update()

        super().mouseMoveEvent(event)

    def leaveEvent(self, event) -> None:
        if self._hover_index != -1:
            self._hover_index = -1
            self.update()
        super().leaveEvent(event)
