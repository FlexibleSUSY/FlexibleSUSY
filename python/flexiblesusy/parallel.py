# ====================================================================
# This file is part of FlexibleSUSY.
#
# FlexibleSUSY is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published
# by the Free Software Foundation, either version 3 of the License,
# or (at your option) any later version.
#
# FlexibleSUSY is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
# General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with FlexibleSUSY.  If not, see
# <http://www.gnu.org/licenses/>.
# ====================================================================

"""Model.calculate_many(): many parameter points in parallel processes.

FlexibleSUSY, Collier and LoopTools keep global state, so calculations
can't run in threads of one process.  calculate_many() runs them in a
small pool of worker processes, each with the model's module loaded once.
Unlike multiprocessing.Pool, it can stop a single point (timeout) and
replace a worker that crashed (e.g. an abort() in the C++ code), so that
one bad point doesn't end the scan.
"""

from __future__ import annotations

import multiprocessing
import os
import pickle
import time
from collections import deque
from dataclasses import dataclass
from multiprocessing.connection import wait
from typing import Any, Callable, Deque, Iterable, Iterator, List, Optional, Tuple

from .errors import BackendError, CalculationError, InputError
from .loop_library import loop_library, set_loop_library


def _picklable_error(error: BaseException) -> BaseException:
    try:
        pickle.dumps(error)
        return error
    except Exception:  # pylint: disable=broad-except
        return BackendError(f"{type(error).__name__}: {error}")


def _strip_metadata(value: Any) -> Any:
    """The metadata is the same for all results: it isn't sent back (the
    main process puts the model's metadata back, see _restore_metadata)."""
    from .result import Result  # pylint: disable=import-outside-toplevel
    if isinstance(value, Result):
        value.metadata = None
    elif isinstance(value, CalculationError) and isinstance(value.result, Result):
        value.result.metadata = None
    return value


def _worker(conn, name: str, root: str, lilith_database: Optional[str], library,
            then: Optional[Callable], raise_on_problems: bool) -> None:
    """Runs in a worker process: calculates the points sent to it."""
    from .model import Model  # pylint: disable=import-outside-toplevel
    try:
        model = Model(name, root=root, lilith_database=lilith_database)
        set_loop_library(library)
        model.backend  # load the module now, so that an error is seen at once
    except BaseException as e:  # pylint: disable=broad-except
        conn.send(("init-error", None, _picklable_error(e)))
        return
    conn.send(("ready", None, None))
    while True:
        try:
            task = conn.recv()
        except EOFError:
            return
        if task is None:
            return
        index, point = task
        try:
            result = model.calculate(point, raise_on_problems=raise_on_problems)
            message = ("ok", index, _strip_metadata(then(result) if then else result))
        except Exception as e:  # pylint: disable=broad-except
            message = ("error", index, _strip_metadata(_picklable_error(e)))
        try:
            conn.send(message)
        except Exception as e:  # pylint: disable=broad-except
            conn.send(("error", index, BackendError(
                f"the result of point {index} can't be sent to the main process: {e}")))


_END = object()     # end of the points


@dataclass
class _Worker:
    process: Any
    conn: Any
    state: str = "starting"          # starting, idle, busy
    task: Optional[int] = None
    since: float = 0.0


def _default_start_method() -> str:
    # forkserver: workers are forked from a clean server process, not from
    # the main process with its threads and loaded modules
    methods = multiprocessing.get_all_start_methods()
    return "forkserver" if "forkserver" in methods else "spawn"


def _check_arguments(then, processes, timeout) -> None:
    if then is not None:
        try:
            pickle.dumps(then)
        except Exception as e:
            raise InputError("then must be picklable, e.g. a function defined at the top level "
                             f"of a module, not a lambda or a nested function ({e})") from None
    if processes is not None and processes < 1:
        raise InputError(f"processes must be at least 1, not {processes}")
    if timeout is not None and timeout <= 0:
        raise InputError(f"timeout must be positive, not {timeout}")


def calculate_iter(model, points: Iterable[Any], processes: Optional[int] = None,
                   then: Optional[Callable[[Any], Any]] = None,
                   timeout: Optional[float] = None, raise_on_problems: bool = False,
                   start_method: Optional[str] = None) -> Iterator[Tuple[int, Any]]:
    """See Model.calculate_iter()."""
    _check_arguments(then, processes, timeout)   # at the call, not at the first next()
    n = processes or os.cpu_count() or 1
    try:
        n = min(n, len(points))                  # type: ignore[arg-type]
    except TypeError:
        pass                                     # a generator: length unknown
    ctx = multiprocessing.get_context(start_method or _default_start_method())
    args = (model.name, str(model.root), model.lilith_database, loop_library(), then,
            raise_on_problems)
    return _stream(model, iter(points), n, ctx, args, timeout)


def _stream(model, points: Iterator[Any], n: int, ctx, args, timeout: Optional[float]
            ) -> Iterator[Tuple[int, Any]]:
    """The pool: yields (index, value) as the points finish.  The points are
    read only when a worker is free, so they can come from a generator."""
    first = next(points, _END) if n > 0 else _END
    if first is _END:
        return
    queued: Deque[Tuple[int, Any]] = deque([(0, first)])
    count = 1                                    # points read so far

    def next_task() -> Optional[Tuple[int, Any]]:
        nonlocal count
        if queued:
            return queued.popleft()
        point = next(points, _END)
        if point is _END:
            return None
        count += 1
        return count - 1, point

    def start() -> _Worker:
        parent, child = ctx.Pipe()
        process = ctx.Process(target=_worker, args=(child, *args), daemon=True)
        process.start()
        child.close()
        return _Worker(process=process, conn=parent)

    def replace(worker: _Worker) -> None:
        if worker.process.is_alive():
            worker.process.kill()
        worker.process.join()
        worker.conn.close()
        workers[workers.index(worker)] = start()

    workers = [start() for _ in range(n)]
    exhausted = False
    try:
        while True:
            for worker in workers:
                if worker.state == "idle" and not exhausted:
                    task = next_task()
                    if task is None:
                        exhausted = True
                        continue
                    worker.conn.send(task)
                    worker.state, worker.task, worker.since = "busy", task[0], time.monotonic()
            busy = [w for w in workers if w.state == "busy"]
            if exhausted and not busy:
                return
            wait_for = None
            if timeout is not None and busy:
                wait_for = max(0.0, min(w.since for w in busy) + timeout - time.monotonic())
            ready = set(wait([w.conn for w in workers] + [w.process.sentinel for w in workers],
                             wait_for))
            for worker in list(workers):
                message = None
                if worker.conn in ready or worker.process.sentinel in ready:
                    try:
                        if worker.conn.poll():
                            message = worker.conn.recv()
                    except (EOFError, OSError):
                        message = None
                if message is not None:
                    kind, index, value = message
                    if kind == "init-error":
                        raise value
                    if kind == "ready":
                        worker.state = "idle"
                    else:
                        worker.state, worker.task = "idle", None
                        yield index, _restore_metadata(value, model.metadata)
                elif worker.process.sentinel in ready and not worker.process.is_alive():
                    if worker.state == "starting":
                        raise BackendError("a worker process ended while loading the model "
                                           f"(exit code {worker.process.exitcode})")
                    index = worker.task
                    crashed = worker.state == "busy"
                    replace(worker)
                    if crashed:
                        yield index, BackendError(
                            f"the worker process crashed while calculating point {index} "
                            f"(exit code {worker.process.exitcode})")
                elif (worker.state == "busy" and timeout is not None
                      and time.monotonic() - worker.since >= timeout):
                    index = worker.task
                    replace(worker)
                    yield index, BackendError(f"point {index} took longer than {timeout} s: stopped")
    finally:
        # also when the consumer stops early (break, close(), an exception)
        for worker in workers:
            try:
                worker.conn.send(None)
            except (OSError, ValueError):
                pass
        deadline = time.monotonic() + 5
        for worker in workers:
            worker.process.join(max(0.0, deadline - time.monotonic()))
            if worker.process.is_alive():
                worker.process.kill()
                worker.process.join()
            worker.conn.close()


def calculate_many(model, points: Iterable[Any], **kwargs) -> List[Any]:
    """See Model.calculate_many(): calculate_iter() collected in the order
    of the points."""
    points = list(points)
    results: List[Any] = [None] * len(points)
    for index, value in calculate_iter(model, points, **kwargs):
        results[index] = value
    return results


def _restore_metadata(value: Any, metadata: Any) -> Any:
    from .result import Result  # pylint: disable=import-outside-toplevel
    if isinstance(value, Result) and value.metadata is None:
        value.metadata = metadata
    elif isinstance(value, CalculationError) and isinstance(value.result, Result) \
            and value.result.metadata is None:
        value.result.metadata = metadata
    return value
