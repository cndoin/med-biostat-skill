# SKILL-OWNED
"""Check raw survival endpoints before a numeric engine can coerce them."""
from scripts._common import CaliberError


def encode_event(status, coding):
    """Map an explicitly declared event/censor pair to 1/0, retaining missing rows."""
    if not isinstance(coding, dict) or any(coding.get(k) in (None, "")
                                           for k in ("event", "censored")):
        raise CaliberError([status.name])
    event, censored = coding["event"], coding["censored"]
    if event == censored:
        raise ValueError(f"{status.name}: event and censored codes must differ")
    invalid = status.notna() & ~status.isin([event, censored])
    if invalid.any():
        i = invalid[invalid].index[0]
        raise ValueError(f"{status.name}: unexpected value {status.loc[i]!s} at index {i}, "
                         f"expected {censored} (censored) or {event} (event)")
    return status.map({censored: 0, event: 1})
