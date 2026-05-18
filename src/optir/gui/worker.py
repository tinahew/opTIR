"""Background worker thread for OpTIR computation.

Runs the OpTIR engine in a QThread to keep the GUI responsive.
Emits progress signals during computation and result/failed signals on completion.
"""

from PySide6.QtCore import QThread, Signal

from optir.engine import OpTIRParams, TIRCandidate, run_optir


class OpTIRWorker(QThread):
    """Worker thread for running OpTIR computation in the background.

    Signals:
        progress: Emitted with (done, total) during computation.
        finished_ok: Emitted with list[TIRCandidate] on successful completion.
        cancelled: Emitted when the user cancels the computation.
        failed: Emitted with error message string on failure.
    """

    progress = Signal(int, int)
    finished_ok = Signal(list)
    cancelled = Signal()
    failed = Signal(str)

    def __init__(self, params: OpTIRParams, parent=None):
        """Initialize the worker.

        Args:
            params: OpTIR optimization parameters.
            parent: Parent QObject.
        """
        super().__init__(parent)
        self.params = params
        self._cancelled = False

    def run(self) -> None:
        """Execute the OpTIR computation in the background thread."""
        try:
            results = run_optir(
                self.params,
                progress_cb=self._on_progress,
                cancel_flag=self._is_cancelled,
            )
            if self._cancelled:
                self.cancelled.emit()
            else:
                self.finished_ok.emit(results)
        except Exception as e:
            if self._cancelled:
                self.cancelled.emit()
            else:
                self.failed.emit(str(e))

    def cancel(self) -> None:
        """Request cancellation of the computation."""
        self._cancelled = True

    def _on_progress(self, done: int, total: int) -> None:
        """Emit progress signal.

        Args:
            done: Number of completed computations.
            total: Total number of computations.
        """
        if not self._cancelled:
            self.progress.emit(done, total)

    def _is_cancelled(self) -> bool:
        """Check if cancellation has been requested.

        Returns:
            True if the computation should be cancelled.
        """
        return self._cancelled
