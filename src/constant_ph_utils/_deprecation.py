"""
Keyword names renamed in 0.4: the old keyword keeps working until 0.5, and
each use warns (FutureWarning). The renamed functions, classes and constants
are kept by each module's ``_RENAMED`` table instead.
"""
import functools
import warnings


def renamed_parameters(**renamed):
    """
    Accept the old keyword names of a function's parameters until 0.5.

    ``renamed`` maps each old keyword to its new name, for example
    ``renamed_parameters(group="residue")``. A call with the old keyword warns
    and passes the value under the new name; a call with both is an error.
    """
    def decorate(func):
        @functools.wraps(func)
        def wrapper(*args, **kwargs):
            for old, new in renamed.items():
                if old in kwargs:
                    if new in kwargs:
                        raise TypeError(f"{func.__name__}() got both {old!r} and {new!r}; "
                                        f"use {new!r}.")
                    warnings.warn(f"{func.__name__}({old}=...) is deprecated and will be "
                                  f"removed in 0.5; use {func.__name__}({new}=...).",
                                  FutureWarning, stacklevel=2)
                    kwargs[new] = kwargs.pop(old)
            return func(*args, **kwargs)
        return wrapper
    return decorate
