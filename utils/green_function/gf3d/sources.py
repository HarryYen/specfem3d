"""Seismic sources, and how to read them from specfem's own files.

Parsing happens here, in Python, and not in the library. That is deliberate:
reading a CMTSOLUTION in Fortran means ``get_cmt()``, which ends the process
on malformed input, and a ``stop`` inside a shared object takes the
interpreter with it. So the C API takes numbers, and turning a file into
numbers is this module's job -- where a bad file is a ``ValueError`` with a
line number.

Both readers follow the format the solver reads: one ``name: value`` per
line, in a fixed order, with the value being whatever follows the last
colon. Fortran ``d`` exponents (``1.0d15``) are accepted.

Positions
---------
A position is the three numbers of the source file, in the conventions of
the run that wrote the database: ``latorUTM`` and ``longorUTM`` in degrees
(in metres when the mesh was built with ``SUPPRESS_UTM_PROJECTION``), and
``depth`` below the free surface in km (``z`` in metres when the database was
written with ``USE_SOURCES_RECEIVERS_Z``). ``db.info["suppress_utm"]`` and
``db.info["use_z"]`` say which.

The solver's reader ignores the labels, so a file may say ``latitude:`` and
``longitude:`` or ``latorUTM:`` and ``longorUTM:``. The first pair is taken as
a statement that the numbers are degrees: ``read()`` sets ``geographic`` and
the library then refuses the source for a database whose mesh is not in UTM,
where degrees would land it silently near the mesh origin. A source built in
memory says the same thing with ``geographic=True``.
"""

from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from pathlib import Path

from ._lib import CSource, GF_SRC_CMT, GF_SRC_FORCE

__all__ = ["CMTSource", "ForceSource"]


def _to_float(text: str, where: str) -> float:
    """A float, accepting Fortran's d exponent."""
    cleaned = text.strip().replace("d", "e").replace("D", "E")
    try:
        return float(cleaned)
    except ValueError:
        raise ValueError(f"{where}: expected a number, got {text.strip()!r}") from None


def _value(line: str, where: str) -> str:
    """Everything after the last colon."""
    if ":" not in line:
        raise ValueError(f"{where}: expected 'name: value', got {line.strip()!r}")
    return line.rsplit(":", 1)[1]


def _label(line: str) -> str:
    """The label before the first colon, lower case."""
    return line.split(":", 1)[0].strip().lower()


def _geographic(lines: list[str]) -> bool:
    """Whether the two horizontal coordinates are labelled latitude/longitude.

    The library's own file check (``gf_check_coord_labels``) looks at every
    line for a label that starts with ``latitude`` or ``longitude``; so does
    this.
    """
    return any(
        _label(line).startswith(("latitude", "longitude")) for line in lines if ":" in line
    )


def _lines(path, nexpected: int, kind: str) -> list[str]:
    path = Path(path)
    try:
        raw = path.read_text().splitlines()
    except OSError as exc:
        raise ValueError(f"cannot read {kind} {path}: {exc}") from None
    if len(raw) < nexpected:
        raise ValueError(
            f"{path}: a {kind} has {nexpected} lines, this one has {len(raw)}"
        )
    return raw


@dataclass
class CMTSource:
    """A moment-tensor (centroid) source.

    Field names and units are the CMTSOLUTION's own: ``latorUTM`` and
    ``longorUTM`` (degrees, or m), ``depth`` (km, or z in m), seconds, and
    dyne-cm for the moment tensor in the Harvard convention (r up, t south,
    p east). ``hdur`` is the *triangle* half duration as the file writes it;
    the Gaussian width specfem actually uses is ``hdur/1.628``, and the
    library applies that itself.

    ``time_shift`` is metadata. The traces returned by this package have
    ``t = 0`` at the centroid time, so the shift belongs in an absolute
    start time and never in the trace.
    """

    latorUTM: float = 0.0
    longorUTM: float = 0.0
    depth: float = 0.0
    """Centroid depth below the free surface, km (or z, m)."""
    hdur: float = 0.0
    time_shift: float = 0.0
    Mrr: float = 0.0
    Mtt: float = 0.0
    Mpp: float = 0.0
    Mrt: float = 0.0
    Mrp: float = 0.0
    Mtp: float = 0.0
    geographic: bool = False
    """True: latorUTM and longorUTM are latitude and longitude, in degrees."""
    origin_time: datetime | None = None
    """The PDE line's time, if the file carried one."""
    event_name: str = ""
    region: str = ""

    @property
    def tensor(self) -> tuple:
        """``(Mrr, Mtt, Mpp, Mrt, Mrp, Mtp)`` in dyne-cm, the order the
        moment-tensor partials come back in."""
        return (self.Mrr, self.Mtt, self.Mpp, self.Mrt, self.Mrp, self.Mtp)

    @property
    def centroid_time(self) -> datetime | None:
        """``origin_time + time_shift``: the instant ``t = 0`` refers to."""
        if self.origin_time is None:
            return None
        return self.origin_time + timedelta(seconds=self.time_shift)

    @classmethod
    def read(cls, path) -> "CMTSource":
        """Read a 13-line CMTSOLUTION."""
        raw = _lines(path, 13, "CMTSOLUTION")
        src = cls()

        # the PDE header: fixed columns, not name: value
        pde = raw[0].split()
        if len(pde) >= 7:
            try:
                year, month, day = int(pde[1]), int(pde[2]), int(pde[3])
                hour, minute = int(pde[4]), int(pde[5])
                second = float(pde[6])
                whole = int(second)
                src.origin_time = datetime(
                    year, month, day, hour, minute, whole,
                    int(round((second - whole) * 1e6)), tzinfo=timezone.utc,
                )
            except (ValueError, IndexError):
                src.origin_time = None  # a header we do not recognise is not fatal
            src.region = " ".join(pde[12:]) if len(pde) > 12 else ""

        src.event_name = _value(raw[1], f"{path}:2").strip()
        src.time_shift = _to_float(_value(raw[2], f"{path}:3"), f"{path}:3")
        src.hdur = _to_float(_value(raw[3], f"{path}:4"), f"{path}:4")
        src.latorUTM = _to_float(_value(raw[4], f"{path}:5"), f"{path}:5")
        src.longorUTM = _to_float(_value(raw[5], f"{path}:6"), f"{path}:6")
        src.depth = _to_float(_value(raw[6], f"{path}:7"), f"{path}:7")
        for i, name in enumerate(("Mrr", "Mtt", "Mpp", "Mrt", "Mrp", "Mtp")):
            setattr(src, name, _to_float(_value(raw[7 + i], f"{path}:{8+i}"), f"{path}:{8+i}"))
        src.geographic = _geographic(raw[1:13])

        return src

    def _to_struct(self) -> CSource:
        c = CSource()
        c.source_type = GF_SRC_CMT
        c.force_stf = 0
        c.geographic = 1 if self.geographic else 0
        c.latorUTM = self.latorUTM
        c.longorUTM = self.longorUTM
        c.depth = self.depth
        c.hdur = self.hdur
        c.time_shift = self.time_shift
        for i, v in enumerate(self.tensor):
            c.moment[i] = v
        c.force_factor = 0.0
        for i in range(3):
            c.force_dir[i] = 0.0
        return c


@dataclass
class ForceSource:
    """A point-force source.

    ``f0`` is the FORCESOLUTION's own ``hdurorf0`` field: a dominant
    frequency for a Ricker (``stf = 1``), a Gaussian half duration
    otherwise. ``factor`` is in Newtons and ``direction`` is ``(E, N, Z_up)``
    of arbitrary length -- the magnitude lives entirely in ``factor``. The
    position is as for :class:`CMTSource`.
    """

    latorUTM: float = 0.0
    longorUTM: float = 0.0
    depth: float = 0.0
    """Source depth below the free surface, km (or z, m)."""
    f0: float = 0.0
    time_shift: float = 0.0
    stf: int = 0
    """0 Gaussian, 1 Ricker, 2 step, 3 monochromatic, 4 Gaussian (Meschede)."""
    factor: float = 1.0e15
    """Newtons."""
    direction: tuple = (0.0, 0.0, 1.0)
    """(E, N, Z up)."""
    geographic: bool = False
    """True: latorUTM and longorUTM are latitude and longitude, in degrees."""
    label: str = ""

    @classmethod
    def read(cls, path) -> "ForceSource":
        """Read an 11-line FORCESOLUTION.

        Every line is read by position, and only the value after the last
        colon is used, as the solver's reader does.
        """
        raw = _lines(path, 11, "FORCESOLUTION")
        src = cls()

        first = raw[0].split()
        src.label = first[-1] if len(first) > 1 else ""

        src.time_shift = _to_float(_value(raw[1], f"{path}:2"), f"{path}:2")
        src.f0 = _to_float(_value(raw[2], f"{path}:3"), f"{path}:3")
        src.latorUTM = _to_float(_value(raw[3], f"{path}:4"), f"{path}:4")
        src.longorUTM = _to_float(_value(raw[4], f"{path}:5"), f"{path}:5")
        src.depth = _to_float(_value(raw[5], f"{path}:6"), f"{path}:6")
        src.stf = int(_to_float(_value(raw[6], f"{path}:7"), f"{path}:7"))
        src.factor = _to_float(_value(raw[7], f"{path}:8"), f"{path}:8")
        src.direction = (
            _to_float(_value(raw[8], f"{path}:9"), f"{path}:9"),
            _to_float(_value(raw[9], f"{path}:10"), f"{path}:10"),
            _to_float(_value(raw[10], f"{path}:11"), f"{path}:11"),
        )
        src.geographic = _geographic(raw[1:11])
        return src

    def _to_struct(self) -> CSource:
        c = CSource()
        c.source_type = GF_SRC_FORCE
        c.force_stf = int(self.stf)
        c.geographic = 1 if self.geographic else 0
        c.latorUTM = self.latorUTM
        c.longorUTM = self.longorUTM
        c.depth = self.depth
        c.hdur = self.f0
        c.time_shift = self.time_shift
        for i in range(6):
            c.moment[i] = 0.0
        c.force_factor = self.factor
        for i in range(3):
            c.force_dir[i] = self.direction[i]
        return c
