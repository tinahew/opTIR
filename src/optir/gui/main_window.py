"""PySide6 main window for OpTIR GUI.

Provides a graphical interface for:
- Entering amino acid sequences and selecting vectors
- Configuring ΔG threshold and other parameters
- Running OpTIR computation in a background thread
- Viewing, copying, and exporting results
- Visualising RNA secondary structure for selected candidates
- Switching UI language between English and Chinese at runtime
"""

import csv
import os
import sys
import time
from pathlib import Path

from PySide6.QtCore import Qt, QTimer
from PySide6.QtGui import QAction, QColor, QFont, QIcon
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QProgressBar,
    QPushButton,
    QSplitter,
    QSpinBox,
    QStatusBar,
    QTableWidget,
    QTableWidgetItem,
    QTextEdit,
    QVBoxLayout,
    QWidget,
)

from optir.engine import OpTIRParams, TIRCandidate
from optir.vectors import list_vectors, VECTORS
from optir.folding import fold_structure, parse_pairs
from optir.utils import format_time, parse_fasta
from optir.gui.worker import OpTIRWorker
from optir.gui.i18n import tr, set_language, get_language
from optir.gui.structure_view import RNAStructureWidget


class OpTIRMainWindow(QMainWindow):
    """Main window for the OpTIR application."""

    def __init__(self):
        """Initialize the main window."""
        super().__init__()
        self.setWindowTitle(tr("window_title"))
        self.setMinimumSize(1000, 750)
        self.resize(1280, 860)

        self._worker: OpTIRWorker | None = None
        self._results: list[TIRCandidate] = []
        self._start_time: float = 0.0
        self._total_combinations: int = 0

        self._init_ui()
        self._init_menu()
        self._connect_signals()

    # ------------------------------------------------------------------ #
    # UI construction
    # ------------------------------------------------------------------ #

    def _init_ui(self) -> None:
        """Build the UI layout."""
        central = QWidget()
        self.setCentralWidget(central)
        main_layout = QVBoxLayout(central)
        main_layout.setSpacing(8)

        # --- Input Group ---
        self.input_group = QGroupBox(tr("group_input"))
        input_layout = QGridLayout()
        input_layout.setSpacing(6)

        # AA sequence
        self.seq_label = QLabel(tr("label_sequence"))
        input_layout.addWidget(self.seq_label, 0, 0)
        self.aa_input = QLineEdit()
        self.aa_input.setPlaceholderText(tr("placeholder_sequence"))
        self.aa_input.setMaxLength(12)
        self.aa_input.setToolTip(tr("tooltip_sequence"))
        input_layout.addWidget(self.aa_input, 0, 1)

        self.fasta_btn = QPushButton(tr("btn_load_fasta"))
        self.fasta_btn.setFixedWidth(120)
        self.fasta_btn.setToolTip(tr("tooltip_load_fasta"))
        input_layout.addWidget(self.fasta_btn, 0, 2)

        # Vector selection
        self.vector_label = QLabel(tr("label_vector"))
        input_layout.addWidget(self.vector_label, 1, 0)
        self.vector_combo = QComboBox()
        self.vector_combo.addItems(list_vectors())
        input_layout.addWidget(self.vector_combo, 1, 1)

        # Custom upstream
        self.upstream_label = QLabel(tr("label_custom_upstream"))
        input_layout.addWidget(self.upstream_label, 2, 0)
        self.upstream_input = QLineEdit()
        self.upstream_input.setPlaceholderText(tr("placeholder_custom_upstream"))
        self.upstream_input.setEnabled(False)
        input_layout.addWidget(self.upstream_input, 2, 1)

        # Parameters row
        params_layout = QHBoxLayout()

        self.threshold_label = QLabel(tr("label_threshold"))
        params_layout.addWidget(self.threshold_label)
        self.threshold_spin = QDoubleSpinBox()
        self.threshold_spin.setRange(-50.0, 10.0)
        self.threshold_spin.setValue(-6.0)
        self.threshold_spin.setSingleStep(0.5)
        self.threshold_spin.setDecimals(1)
        params_layout.addWidget(self.threshold_spin)

        self.rare_checkbox = QCheckBox(tr("checkbox_rare"))
        self.rare_checkbox.setChecked(True)
        params_layout.addWidget(self.rare_checkbox)

        self.top_label = QLabel(tr("label_top_n"))
        params_layout.addWidget(self.top_label)
        self.top_spin = QSpinBox()
        self.top_spin.setRange(1, 1000)
        self.top_spin.setValue(30)
        params_layout.addWidget(self.top_spin)

        self.workers_label = QLabel(tr("label_workers"))
        params_layout.addWidget(self.workers_label)
        self.workers_combo = QComboBox()
        cpu_count = os.cpu_count() or 2
        self.workers_combo.addItem(tr("workers_auto"))
        for i in range(1, cpu_count + 1):
            self.workers_combo.addItem(str(i))
        self.workers_combo.setCurrentIndex(0)
        params_layout.addWidget(self.workers_combo)

        params_layout.addStretch()
        input_layout.addLayout(params_layout, 3, 0, 1, 3)

        self.input_group.setLayout(input_layout)
        main_layout.addWidget(self.input_group)

        # --- Control Buttons ---
        btn_layout = QHBoxLayout()

        self.start_btn = QPushButton(tr("btn_start"))
        self.start_btn.setStyleSheet(
            "QPushButton { background-color: #4CAF50; color: white; "
            "font-weight: bold; padding: 8px 20px; border-radius: 4px; }"
            "QPushButton:hover { background-color: #45a049; }"
            "QPushButton:disabled { background-color: #cccccc; }"
        )
        btn_layout.addWidget(self.start_btn)

        self.cancel_btn = QPushButton(tr("btn_cancel"))
        self.cancel_btn.setEnabled(False)
        self.cancel_btn.setStyleSheet(
            "QPushButton { background-color: #f44336; color: white; "
            "font-weight: bold; padding: 8px 20px; border-radius: 4px; }"
            "QPushButton:hover { background-color: #da190b; }"
            "QPushButton:disabled { background-color: #cccccc; }"
        )
        btn_layout.addWidget(self.cancel_btn)

        self.export_csv_btn = QPushButton(tr("btn_export_csv"))
        self.export_csv_btn.setEnabled(False)
        btn_layout.addWidget(self.export_csv_btn)

        self.export_fasta_btn = QPushButton(tr("btn_export_fasta"))
        self.export_fasta_btn.setEnabled(False)
        btn_layout.addWidget(self.export_fasta_btn)

        btn_layout.addStretch()
        main_layout.addLayout(btn_layout)

        # --- Progress ---
        progress_layout = QHBoxLayout()
        self.progress_bar = QProgressBar()
        self.progress_bar.setValue(0)
        progress_layout.addWidget(self.progress_bar)

        self.progress_label = QLabel(tr("status_ready"))
        self.progress_label.setFixedWidth(280)
        progress_layout.addWidget(self.progress_label)
        main_layout.addLayout(progress_layout)

        # --- Results + Structure Splitter ---
        splitter = QSplitter(Qt.Orientation.Horizontal)

        # Results table (left)
        self.results_table = QTableWidget()
        self.results_table.setColumnCount(5)
        self.results_table.setHorizontalHeaderLabels([
            tr("col_rank"), tr("col_dg"), tr("col_rare"),
            tr("col_rare_pos"), tr("col_dna"),
        ])
        self.results_table.horizontalHeader().setSectionResizeMode(
            0, QHeaderView.ResizeMode.ResizeToContents
        )
        self.results_table.horizontalHeader().setSectionResizeMode(
            1, QHeaderView.ResizeMode.ResizeToContents
        )
        self.results_table.horizontalHeader().setSectionResizeMode(
            2, QHeaderView.ResizeMode.ResizeToContents
        )
        self.results_table.horizontalHeader().setSectionResizeMode(
            3, QHeaderView.ResizeMode.ResizeToContents
        )
        self.results_table.horizontalHeader().setSectionResizeMode(
            4, QHeaderView.ResizeMode.Stretch
        )
        self.results_table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.results_table.setSelectionBehavior(
            QTableWidget.SelectionBehavior.SelectRows
        )
        self.results_table.setSelectionMode(
            QTableWidget.SelectionMode.SingleSelection
        )
        self.results_table.setAlternatingRowColors(True)
        splitter.addWidget(self.results_table)

        # Structure panel (right)
        struct_widget = QWidget()
        struct_layout = QVBoxLayout(struct_widget)
        struct_layout.setContentsMargins(4, 4, 4, 4)

        self.struct_title_label = QLabel(tr("structure_title"))
        self.struct_title_label.setStyleSheet(
            "font-weight: bold; font-size: 14px; color: #333;"
        )
        struct_layout.addWidget(self.struct_title_label)

        self.struct_dg_label = QLabel("")
        self.struct_dg_label.setStyleSheet("color: #1565C0; font-size: 12px;")
        struct_layout.addWidget(self.struct_dg_label)

        self.structure_view = RNAStructureWidget()
        struct_layout.addWidget(self.structure_view)

        self.struct_hint_label = QLabel(tr("structure_hint"))
        self.struct_hint_label.setStyleSheet("color: #999; font-size: 11px;")
        self.struct_hint_label.setWordWrap(True)
        struct_layout.addWidget(self.struct_hint_label)

        splitter.addWidget(struct_widget)

        # Set initial splitter sizes (table 60%, structure 40%)
        splitter.setSizes([600, 400])
        splitter.setStretchFactor(0, 3)
        splitter.setStretchFactor(1, 2)

        main_layout.addWidget(splitter)

        # Status bar
        self.statusBar().showMessage(tr("status_ready"))

    def _init_menu(self) -> None:
        """Build the menu bar."""
        menu_bar = self.menuBar()

        # File menu
        self.file_menu = menu_bar.addMenu(tr("menu_file"))
        self.export_csv_action = QAction(tr("action_export_csv"), self)
        self.export_csv_action.triggered.connect(self._export_csv)
        self.file_menu.addAction(self.export_csv_action)

        self.export_fasta_action = QAction(tr("action_export_fasta"), self)
        self.export_fasta_action.triggered.connect(self._export_fasta)
        self.file_menu.addAction(self.export_fasta_action)

        self.file_menu.addSeparator()
        self.quit_action = QAction(tr("action_quit"), self)
        self.quit_action.triggered.connect(self.close)
        self.file_menu.addAction(self.quit_action)

        # Language menu
        self.lang_menu = menu_bar.addMenu(tr("menu_language"))
        self.lang_en_action = QAction(tr("action_lang_en"), self)
        self.lang_en_action.triggered.connect(lambda: self._switch_language("en"))
        self.lang_menu.addAction(self.lang_en_action)

        self.lang_zh_action = QAction(tr("action_lang_zh"), self)
        self.lang_zh_action.triggered.connect(lambda: self._switch_language("zh"))
        self.lang_menu.addAction(self.lang_zh_action)

        # Help menu
        self.help_menu = menu_bar.addMenu(tr("menu_help"))
        self.about_action = QAction(tr("action_about"), self)
        self.about_action.triggered.connect(self._show_about)
        self.help_menu.addAction(self.about_action)

    def _connect_signals(self) -> None:
        """Connect UI signals to handlers."""
        self.start_btn.clicked.connect(self._on_start)
        self.cancel_btn.clicked.connect(self._on_cancel)
        self.export_csv_btn.clicked.connect(self._export_csv)
        self.export_fasta_btn.clicked.connect(self._export_fasta)
        self.fasta_btn.clicked.connect(self._load_fasta)
        self.vector_combo.currentTextChanged.connect(self._on_vector_changed)
        self.aa_input.textChanged.connect(self._validate_aa_input)
        self.results_table.itemSelectionChanged.connect(self._on_row_selected)

    # ------------------------------------------------------------------ #
    # Language switching
    # ------------------------------------------------------------------ #

    def _switch_language(self, lang: str) -> None:
        """Switch the GUI language and refresh all visible text."""
        if lang == get_language():
            return
        set_language(lang)
        self._refresh_ui_text()

    def _refresh_ui_text(self) -> None:
        """Re-apply all translatable strings without rebuilding widgets."""
        # Window
        self.setWindowTitle(tr("window_title"))

        # Menu
        self.file_menu.setTitle(tr("menu_file"))
        self.export_csv_action.setText(tr("action_export_csv"))
        self.export_fasta_action.setText(tr("action_export_fasta"))
        self.quit_action.setText(tr("action_quit"))
        self.lang_menu.setTitle(tr("menu_language"))
        self.lang_en_action.setText(tr("action_lang_en"))
        self.lang_zh_action.setText(tr("action_lang_zh"))
        self.help_menu.setTitle(tr("menu_help"))
        self.about_action.setText(tr("action_about"))

        # Input group
        self.input_group.setTitle(tr("group_input"))
        self.seq_label.setText(tr("label_sequence"))
        self.aa_input.setPlaceholderText(tr("placeholder_sequence"))
        self.aa_input.setToolTip(tr("tooltip_sequence"))
        self.fasta_btn.setText(tr("btn_load_fasta"))
        self.fasta_btn.setToolTip(tr("tooltip_load_fasta"))
        self.vector_label.setText(tr("label_vector"))
        self.upstream_label.setText(tr("label_custom_upstream"))
        self.upstream_input.setPlaceholderText(tr("placeholder_custom_upstream"))
        self.threshold_label.setText(tr("label_threshold"))
        self.rare_checkbox.setText(tr("checkbox_rare"))
        self.top_label.setText(tr("label_top_n"))
        self.workers_label.setText(tr("label_workers"))

        # Buttons
        self.start_btn.setText(tr("btn_start"))
        self.cancel_btn.setText(tr("btn_cancel"))
        self.export_csv_btn.setText(tr("btn_export_csv"))
        self.export_fasta_btn.setText(tr("btn_export_fasta"))

        # Progress
        if not self._worker or not self._worker.isRunning():
            self.progress_label.setText(tr("status_ready"))

        # Results table headers
        self.results_table.setHorizontalHeaderLabels([
            tr("col_rank"), tr("col_dg"), tr("col_rare"),
            tr("col_rare_pos"), tr("col_dna"),
        ])

        # Structure panel
        self.struct_title_label.setText(tr("structure_title"))
        self.struct_hint_label.setText(tr("structure_hint"))

        # Status bar
        if not self._worker or not self._worker.isRunning():
            self.statusBar().showMessage(tr("status_ready"))

    # ------------------------------------------------------------------ #
    # Slot Handlers
    # ------------------------------------------------------------------ #

    def _on_vector_changed(self, vector_name: str) -> None:
        """Enable/disable custom upstream input based on vector selection."""
        self.upstream_input.setEnabled(vector_name == "Custom")

    def _validate_aa_input(self) -> None:
        """Validate the amino acid input and highlight errors."""
        text = self.aa_input.text().strip().upper()
        if not text:
            self.aa_input.setStyleSheet("")
            return

        valid = True
        error_msg = ""

        if len(text) > 12:
            error_msg = tr("err_length")
            valid = False
        elif text and text[0] != "M":
            error_msg = tr("err_start_m")
            valid = False
        else:
            valid_chars = set("ACDEFGHIKLMNPQRSTVWY")
            invalid = set(text) - valid_chars
            if invalid:
                error_msg = tr("err_invalid_aa", invalid=", ".join(sorted(invalid)))
                valid = False

        if valid:
            self.aa_input.setStyleSheet("")
        else:
            self.aa_input.setStyleSheet("border: 2px solid red;")
            self.aa_input.setToolTip(error_msg)

    def _on_start(self) -> None:
        """Start the OpTIR computation."""
        aa_seq = self.aa_input.text().strip().upper()
        if len(aa_seq) != 12 or aa_seq[0] != "M":
            self.aa_input.setStyleSheet("border: 2px solid red;")
            self.aa_input.setToolTip(
                tr("err_length") if len(aa_seq) != 12 else tr("err_start_m")
            )
            return

        workers_text = self.workers_combo.currentText()
        n_workers = (
            max(1, (os.cpu_count() or 1) - 1)
            if workers_text in (tr("workers_auto"), "auto")
            else int(workers_text)
        )

        params = OpTIRParams(
            aa_seq=aa_seq,
            vector=self.vector_combo.currentText(),
            custom_upstream=(
                self.upstream_input.text()
                if self.vector_combo.currentText() == "Custom"
                else None
            ),
            dg_threshold=self.threshold_spin.value(),
            allow_rare_if_needed=self.rare_checkbox.isChecked(),
            top_n=self.top_spin.value(),
            n_workers=n_workers,
        )

        # Clear previous results
        self._results = []
        self._total_combinations = 0
        self.results_table.setRowCount(0)
        self.structure_view.clear()
        self.struct_dg_label.setText("")

        # Set up worker
        self._worker = OpTIRWorker(params)
        self._worker.progress.connect(self._on_progress)
        self._worker.finished_ok.connect(self._on_finished)
        self._worker.cancelled.connect(self._on_cancelled)
        self._worker.failed.connect(self._on_failed)

        # Update UI state
        self._set_ui_busy(True)
        self._start_time = time.time()
        self.progress_bar.setValue(0)
        self.progress_label.setText(tr("progress_computing"))
        self.statusBar().showMessage(tr("progress_computing"))

        self._worker.start()

    def _on_cancel(self) -> None:
        """Cancel the running computation."""
        if self._worker and self._worker.isRunning():
            self._worker.cancel()
            self.statusBar().showMessage(tr("status_cancel"))
            self.cancel_btn.setEnabled(False)

    def _on_progress(self, done: int, total: int) -> None:
        """Update progress bar and status."""
        if total > 0:
            pct = int(100 * done / total)
            self.progress_bar.setValue(pct)

            elapsed = time.time() - self._start_time
            if done > 0 and done < total:
                remaining = elapsed * (total - done) / done
                time_str = format_time(remaining)
            else:
                time_str = format_time(0)

            self.progress_label.setText(
                tr("progress_eta", done=done, total=total, eta=time_str)
            )
            self.statusBar().showMessage(
                tr("status_computing", done=done, total=total)
            )
        elif done == 0 and total == 0:
            self.progress_bar.setValue(0)
            self.progress_label.setText(tr("progress_rerunning"))
            self.statusBar().showMessage(tr("status_rerunning"))

    def _on_finished(self, results: list) -> None:
        """Handle computation completion."""
        self._results = results
        self._set_ui_busy(False)

        elapsed = time.time() - self._start_time
        self.progress_bar.setValue(100)
        self.progress_label.setText(tr("progress_completed", elapsed=elapsed))

        has_rare = any(r.used_rare for r in results)
        rare_msg = tr("status_rare_suffix") if has_rare else ""
        self.statusBar().showMessage(
            tr("status_found", count=len(results), elapsed=elapsed, extra=rare_msg)
        )
        if has_rare:
            self.statusBar().setStyleSheet("background-color: #FFF9C4;")
        else:
            self.statusBar().setStyleSheet("")

        self._populate_table(results)

        self.export_csv_btn.setEnabled(len(results) > 0)
        self.export_fasta_btn.setEnabled(len(results) > 0)

    def _on_failed(self, error_msg: str) -> None:
        """Handle computation failure."""
        self._set_ui_busy(False)
        self.progress_bar.setValue(0)
        self.progress_label.setText("Failed")
        self.statusBar().showMessage(f"Error: {error_msg}")

        QMessageBox.critical(
            self, tr("dlg_title_error"),
            f"OpTIR computation failed:\n\n{error_msg}"
        )

    def _on_cancelled(self) -> None:
        """Handle computation cancellation."""
        self._set_ui_busy(False)
        self.progress_bar.setValue(0)
        self.progress_label.setText(tr("status_cancelled"))
        self.statusBar().showMessage(tr("status_cancelled"))

    # ------------------------------------------------------------------ #
    # Results & structure display
    # ------------------------------------------------------------------ #

    def _populate_table(self, results: list[TIRCandidate]) -> None:
        """Fill the results table with candidate data."""
        self.results_table.setRowCount(len(results))
        yes_str = tr("yes")
        no_str = tr("no")

        for i, r in enumerate(results):
            self.results_table.setItem(i, 0, QTableWidgetItem(str(i + 1)))

            dg_item = QTableWidgetItem(f"{r.delta_g:.2f}")
            if r.delta_g > -5.0:
                dg_item.setForeground(QColor("#2E7D32"))
            elif r.delta_g > -8.0:
                dg_item.setForeground(QColor("#F57F17"))
            else:
                dg_item.setForeground(QColor("#C62828"))
            self.results_table.setItem(i, 1, dg_item)

            rare_item = QTableWidgetItem(yes_str if r.used_rare else no_str)
            if r.used_rare:
                rare_item.setForeground(QColor("#FF6F00"))
            self.results_table.setItem(i, 2, rare_item)

            rare_pos = (
                ";".join(str(p) for p in r.rare_positions)
                if r.rare_positions
                else ""
            )
            self.results_table.setItem(i, 3, QTableWidgetItem(rare_pos))
            self.results_table.setItem(i, 4, QTableWidgetItem(r.dna_sequence))

    def _on_row_selected(self) -> None:
        """When a result row is selected, update the structure view."""
        rows = self.results_table.selectionModel().selectedRows()
        if not rows:
            return

        row = rows[0].row()
        if row >= len(self._results):
            return

        candidate = self._results[row]
        structure, dg = fold_structure(candidate.rna_sequence)

        self.struct_dg_label.setText(tr("structure_dg_label", dg=dg))

        if structure:
            pairs = parse_pairs(structure)
            self.structure_view.set_structure(candidate.rna_sequence, pairs)
            self.struct_hint_label.setText("")
        else:
            self.structure_view.clear()
            self.struct_hint_label.setText(tr("structure_backend_na"))

    # ------------------------------------------------------------------ #
    # File I/O
    # ------------------------------------------------------------------ #

    def _load_fasta(self) -> None:
        """Load an amino acid sequence from a FASTA file."""
        path, _ = QFileDialog.getOpenFileName(
            self, tr("dlg_title_open_fasta"), "",
            "FASTA files (*.fasta *.fa *.fna);;All files (*.*)"
        )
        if path:
            try:
                with open(path, "r", encoding="utf-8") as f:
                    text = f.read()
                seq = parse_fasta(text)
                if len(seq) >= 12:
                    self.aa_input.setText(seq[:12])
                else:
                    self.aa_input.setText(seq)
                    self.aa_input.setStyleSheet("border: 2px solid red;")
                    self.aa_input.setToolTip(
                        tr("err_fasta_short", length=len(seq))
                    )
            except Exception as e:
                QMessageBox.warning(
                    self, tr("dlg_title_fasta_err"),
                    f"Failed to read FASTA file:\n{e}"
                )

    def _export_csv(self) -> None:
        """Export results to a CSV file."""
        if not self._results:
            return

        path, _ = QFileDialog.getSaveFileName(
            self, tr("dlg_title_export_csv"), "optir_results.csv",
            "CSV files (*.csv);;All files (*.*)"
        )
        if path:
            try:
                with open(path, "w", newline="", encoding="utf-8") as f:
                    writer = csv.writer(f)
                    writer.writerow([
                        "rank", "delta_g", "used_rare",
                        "rare_positions", "dna_seq",
                    ])
                    for i, r in enumerate(self._results, 1):
                        rare_pos = ";".join(str(p) for p in r.rare_positions)
                        writer.writerow([
                            i, f"{r.delta_g:.2f}",
                            "Yes" if r.used_rare else "No",
                            rare_pos, r.dna_sequence,
                        ])
                self.statusBar().showMessage(f"Results exported to {path}")
            except Exception as e:
                QMessageBox.warning(
                    self, tr("dlg_title_export_err"),
                    f"Failed to export CSV:\n{e}"
                )

    def _export_fasta(self) -> None:
        """Export results as FASTA format."""
        if not self._results:
            return

        path, _ = QFileDialog.getSaveFileName(
            self, tr("dlg_title_export_fasta"), "optir_results.fasta",
            "FASTA files (*.fasta);;All files (*.*)"
        )
        if path:
            try:
                with open(path, "w", encoding="utf-8") as f:
                    for i, r in enumerate(self._results, 1):
                        f.write(f">OpTIR_candidate_{i} dG={r.delta_g:.2f}")
                        if r.used_rare:
                            f.write(" rare_codons=yes")
                        f.write("\n")
                        f.write(f"{r.dna_sequence}\n")
                self.statusBar().showMessage(f"FASTA exported to {path}")
            except Exception as e:
                QMessageBox.warning(
                    self, tr("dlg_title_export_err"),
                    f"Failed to export FASTA:\n{e}"
                )

    def _show_about(self) -> None:
        """Show the About dialog."""
        from optir import __version__
        from optir.folding import get_backend_name

        QMessageBox.about(
            self,
            tr("dlg_title_about"),
            tr("about_text", version=__version__, backend=get_backend_name()),
        )

    # ------------------------------------------------------------------ #
    # Helpers
    # ------------------------------------------------------------------ #

    def _set_ui_busy(self, busy: bool) -> None:
        """Enable/disable UI elements during computation."""
        self.aa_input.setEnabled(not busy)
        self.vector_combo.setEnabled(not busy)
        self.upstream_input.setEnabled(
            not busy and self.vector_combo.currentText() == "Custom"
        )
        self.threshold_spin.setEnabled(not busy)
        self.rare_checkbox.setEnabled(not busy)
        self.top_spin.setEnabled(not busy)
        self.workers_combo.setEnabled(not busy)
        self.start_btn.setEnabled(not busy)
        self.cancel_btn.setEnabled(busy)
        self.fasta_btn.setEnabled(not busy)

    def closeEvent(self, event) -> None:
        """Clean up worker thread on window close."""
        if self._worker and self._worker.isRunning():
            self._worker.cancel()
            self._worker.wait(3000)
        event.accept()


def launch() -> None:
    """Launch the OpTIR GUI application."""
    app = QApplication.instance()
    if app is None:
        app = QApplication(sys.argv)

    app.setStyle("Fusion")

    window = OpTIRMainWindow()
    window.show()

    sys.exit(app.exec())


if __name__ == "__main__":
    launch()
