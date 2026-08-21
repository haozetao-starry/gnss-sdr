"""GPS L2C CM/CL code generation utilities.

The initial states are the IS-GPS-200 octal states for PRNs 1..63 and
159..210.  The implementation follows the 27-bit right-shifting Galois LFSR
used by GNSS-SDR and by the user's independently verified MATLAB/PS/PL check.
"""

from __future__ import annotations

from functools import lru_cache
import hashlib

import numpy as np


L2C_FEEDBACK_MASK = 0x0494953C
CM_CODE_LENGTH = 10_230
CL_CODE_LENGTH = 767_250
CL_SEGMENT_LENGTH = CM_CODE_LENGTH
CL_NUM_SEGMENTS = CL_CODE_LENGTH // CL_SEGMENT_LENGTH


_CM_STATES_OCTAL = """
742417664 756014035 002747144 066265724 601403471 703232733 124510070 617316361
047541621 733031046 713512145 024437606 021264003 230655351 001314400 222021506
540264026 205521705 064022144 120161274 044023533 724744327 045743577 741201660
700274134 010247261 713433445 737324162 311627434 710452007 722462133 050172213
500653703 755077436 136717361 756675453 435506112 771353753 226107701 022025110
402466344 752566114 702011164 041216771 047457275 266333164 713167356 060546335
355173035 617201036 157465571 767360553 023127030 431343777 747317317 045706125
002744276 060036467 217744147 603340174 326616775 063240065 111460621
604055104 157065232 013305707 603552017 230461355 603653437 652346475 743107103
401521277 167335110 014013575 362051132 617753265 216363634 755561123 365304033
625025543 054420334 415473671 662364360 373446602 417564100 000526452 226631300
113752074 706134401 041352546 664630154 276524255 714720530 714051771 044526647
207164322 262120161 204244652 202133131 714351204 657127260 130567507 670517677
607275514 045413633 212645405 613700455 706202440 705056276 020373522 746013617
132720621 434015513 566721727 140633660
""".split()


_CL_STATES_OCTAL = """
624145772 506610362 220360016 710406104 001143345 053023326 652521276 206124777
015563374 561522076 023163525 117776450 606516355 003037343 046515565 671511621
605402220 002576207 525163451 266527765 006760703 501474556 743747443 615534726
763621420 720727474 700521043 222567263 132765304 746332245 102300466 255231716
437661701 717047302 222614207 561123307 240713073 101232630 132525726 315216367
377046065 655351360 435776513 744242321 024346717 562646415 731455342 723352536
000013134 011566642 475432222 463506741 617127534 026050332 733774235 751477772
417631550 052247456 560404163 417751005 004302173 715005045 001154457
605253024 063314262 066073422 737276117 737243704 067557532 227354537 704765502
044746712 720535263 733541364 270060042 737176640 133776704 005645427 704321074
137740372 056375464 704374004 216320123 011322115 761050112 725304036 721320336
443462103 510466244 745522652 373417061 225526762 047614504 034730440 453073141
533654510 377016461 235525312 507056307 221720061 520470122 603764120 145604016
051237167 033326347 534627074 645230164 000171400 022715417 135471311 137422057
714426456 640724672 501254540 513322453
""".split()


if len(_CM_STATES_OCTAL) != 115 or len(_CL_STATES_OCTAL) != 115:
    raise RuntimeError("GPS L2C initial-state table has an invalid length")


def valid_prns() -> tuple[int, ...]:
    """Return PRNs with standardized L2C initial states."""

    return tuple(range(1, 64)) + tuple(range(159, 211))


def _state_index(prn: int) -> int:
    if 1 <= prn <= 63:
        return prn - 1
    if 159 <= prn <= 210:
        return prn - 96
    raise ValueError("L2C PRN must be in 1..63 or 159..210")


def initial_state(prn: int, component: str) -> int:
    """Return the 27-bit initial state for ``CM`` or ``CL``."""

    index = _state_index(int(prn))
    normalized = component.upper()
    if normalized == "CM":
        value = _CM_STATES_OCTAL[index]
    elif normalized == "CL":
        value = _CL_STATES_OCTAL[index]
    else:
        raise ValueError("component must be 'CM' or 'CL'")
    return int(value, 8)


def initial_state_octal(prn: int, component: str) -> str:
    """Return a zero-padded nine-digit octal initial state."""

    return f"{initial_state(prn, component):09o}"


def shift_state(state: int) -> int:
    """Advance the L2C 27-bit Galois LFSR by one chip."""

    output = state & 1
    return (state >> 1) ^ (L2C_FEEDBACK_MASK if output else 0)


def advance_state(state: int, chips: int) -> int:
    """Advance an L2C LFSR state by ``chips`` steps."""

    if chips < 0:
        raise ValueError("chips must be non-negative")
    for _ in range(chips):
        state = shift_state(state)
    return state


def generate_bits(
    prn: int,
    component: str,
    *,
    start_chip: int = 0,
    length: int | None = None,
) -> np.ndarray:
    """Generate logical CM/CL chips as a ``uint8`` NumPy array.

    ``start_chip`` is cyclic within the selected code period.  A requested
    range may wrap over the end of the CM or CL period.
    """

    normalized = component.upper()
    if normalized == "CM":
        period = CM_CODE_LENGTH
    elif normalized == "CL":
        period = CL_CODE_LENGTH
    else:
        raise ValueError("component must be 'CM' or 'CL'")

    if start_chip < 0:
        raise ValueError("start_chip must be non-negative")
    if length is None:
        length = period
    if length < 0:
        raise ValueError("length must be non-negative")

    start_chip %= period
    state = advance_state(initial_state(prn, normalized), start_chip)
    output = np.empty(length, dtype=np.uint8)
    remaining_to_reset = period - start_chip

    for index in range(length):
        output[index] = state & 1
        state = shift_state(state)
        remaining_to_reset -= 1
        if remaining_to_reset == 0 and index + 1 < length:
            state = initial_state(prn, normalized)
            remaining_to_reset = period
    return output


@lru_cache(maxsize=32)
def _cached_bipolar_code(prn: int, component: str) -> np.ndarray:
    bits = generate_bits(prn, component)
    code = (1 - 2 * bits.astype(np.int8)).astype(np.float32)
    code.setflags(write=False)
    return code


def generate_bipolar(
    prn: int,
    component: str,
    *,
    start_chip: int = 0,
    length: int | None = None,
) -> np.ndarray:
    """Generate CM/CL chips mapped as bit 0 -> +1 and bit 1 -> -1."""

    normalized = component.upper()
    period = CM_CODE_LENGTH if normalized == "CM" else CL_CODE_LENGTH
    if normalized not in ("CM", "CL"):
        raise ValueError("component must be 'CM' or 'CL'")
    if start_chip == 0 and (length is None or length == period):
        return _cached_bipolar_code(int(prn), normalized)
    bits = generate_bits(prn, normalized, start_chip=start_chip, length=length)
    return (1 - 2 * bits.astype(np.int8)).astype(np.float32)


def cl_segments(prn: int, fine_chip_offset: int = 0) -> np.ndarray:
    """Return all 75 CM-aligned CL segments for one fine chip offset."""

    code = generate_bipolar(prn, "CL")
    if fine_chip_offset == 0:
        return code.reshape(CL_NUM_SEGMENTS, CL_SEGMENT_LENGTH)
    starts = np.arange(CL_NUM_SEGMENTS, dtype=np.int64) * CL_SEGMENT_LENGTH
    indices = (
        starts[:, np.newaxis]
        + np.arange(CL_SEGMENT_LENGTH, dtype=np.int64)[np.newaxis, :]
        + fine_chip_offset
    ) % CL_CODE_LENGTH
    return code[indices]


def packed_code_sha256(prn: int, component: str) -> str:
    """Return SHA-256 of MSB-first packed logical chips for reproducibility."""

    packed = np.packbits(generate_bits(prn, component), bitorder="big")
    return hashlib.sha256(packed.tobytes()).hexdigest()

