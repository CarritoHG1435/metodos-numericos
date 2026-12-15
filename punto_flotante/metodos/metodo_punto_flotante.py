"""Representación IEEE 754 (32/64 bits), aritmética de k dígitos y análisis de errores."""

from decimal import Decimal, ROUND_DOWN, ROUND_HALF_UP
import math
import struct


def _decodificar_bits(bits: str, precision: int) -> dict:
    """Descompone una cadena exacta de 32 o 64 bits IEEE 754 en sus campos y valor."""
    if precision == 32:
        exp_len, mant_len, bias, fmt = 8, 23, 127, "!f"
        eps_maq = 2.0 ** -23
    elif precision == 64:
        exp_len, mant_len, bias, fmt = 11, 52, 1023, "!d"
        eps_maq = 2.0 ** -52
    else:
        raise ValueError("La precisión IEEE 754 debe ser 32 o 64 bits.")

    signo_bit = bits[0]
    exp_bits = bits[1 : 1 + exp_len]
    mant_bits = bits[1 + exp_len :]

    s = int(signo_bit, 2)
    e_raw = int(exp_bits, 2)
    m_raw = int(mant_bits, 2)
    e_max = (1 << exp_len) - 1

    raw_bytes = int(bits, 2).to_bytes(precision // 8, byteorder="big")
    valor_float = struct.unpack(fmt, raw_bytes)[0]
    hex_repr = "0x" + raw_bytes.hex().upper()

    if e_raw == 0:
        if m_raw == 0:
            tipo = "Cero con signo"
            exp_real = 1 - bias
            formula_latex = rf"(-1)^{{{s}}} \times 0 = {'-0' if s else '+0'}"
        else:
            tipo = "Subnormal"
            exp_real = 1 - bias
            frac_dec = m_raw / (2 ** mant_len)
            formula_latex = rf"(-1)^{{{s}}} \times (0 + {frac_dec:.10g}) \times 2^{{{exp_real}}}"
    elif e_raw == e_max:
        if m_raw == 0:
            tipo = "Infinito"
            exp_real = None
            formula_latex = r"-\infty" if s else r"+\infty"
        else:
            tipo = "NaN (Not a Number)"
            exp_real = None
            formula_latex = r"\text{NaN}"
    else:
        tipo = "Normalizado"
        exp_real = e_raw - bias
        frac_dec = m_raw / (2 ** mant_len)
        formula_latex = rf"(-1)^{{{s}}} \times \left(1 + {frac_dec:.10g}\right) \times 2^{{{e_raw} - {bias}}} = (-1)^{{{s}}} \times {1.0 + frac_dec:.10g} \times 2^{{{exp_real}}}"

    valor_exacto_dec = Decimal.from_float(valor_float) if math.isfinite(valor_float) else None

    return {
        "precision": precision,
        "bits": bits,
        "signo_bit": signo_bit,
        "exp_bits": exp_bits,
        "mant_bits": mant_bits,
        "signo": -1 if s == 1 else 1,
        "exp_almacenado": e_raw,
        "bias": bias,
        "exp_real": exp_real,
        "mantisa_entera": m_raw,
        "tipo": tipo,
        "hex_repr": hex_repr,
        "valor_float": valor_float,
        "valor_exacto_dec": valor_exacto_dec,
        "epsilon_maquina": eps_maq,
        "formula_latex": formula_latex,
    }


def decimal_a_ieee754(valor_str: str, precision: int = 64) -> dict:
    """
    Convierte una cadena decimal (ej. '0.1', '-6.5', '1e-10', 'inf') a su representación IEEE 754
    en 32 o 64 bits y calcula el error exacto de representación en binario.
    """
    texto = str(valor_str).strip()
    if not texto:
        raise ValueError("Ingresa un número decimal válido.")

    try:
        val_float = float(texto)
    except ValueError as exc:
        raise ValueError(f"No se pudo interpretar '{texto}' como número decimal.") from exc

    if precision == 32:
        try:
            empaquetado = struct.pack("!f", val_float)
        except OverflowError:
            empaquetado = struct.pack("!f", math.copysign(math.inf, val_float))
    elif precision == 64:
        empaquetado = struct.pack("!d", val_float)
    else:
        raise ValueError("La precisión IEEE 754 debe ser 32 o 64 bits.")

    bits = "".join(f"{byte:08b}" for byte in empaquetado)
    info = _decodificar_bits(bits, precision)

    err_repr = None
    if info["valor_exacto_dec"] is not None:
        try:
            dec_entrada = Decimal(texto)
            if dec_entrada.is_finite():
                err_repr = abs(dec_entrada - info["valor_exacto_dec"])
        except Exception:
            err_repr = None

    info["entrada_texto"] = texto
    info["error_representacion"] = err_repr
    return info


def ieee754_a_decimal(bits_str: str) -> dict:
    """Decodifica una cadena de 32 o 64 bits IEEE 754 (ignora espacios y guiones bajos)."""
    limpio = bits_str.replace(" ", "").replace("_", "").replace("-", "").strip()
    if len(limpio) not in (32, 64):
        raise ValueError(
            f"Se esperaban exactamente 32 o 64 bits, pero se recibieron {len(limpio)} caracteres."
        )
    if any(ch not in ("0", "1") for ch in limpio):
        raise ValueError("La cadena binaria únicamente puede contener los dígitos '0' y '1'.")
    return _decodificar_bits(limpio, len(limpio))


def calcular_errores(p_exacto: float, p_aprox: float) -> dict:
    """Calcula error absoluto, relativo, porcentual y cifras significativas garantizadas."""
    p = float(p_exacto)
    pa = float(p_aprox)
    if not (math.isfinite(p) and math.isfinite(pa)):
        raise ValueError("Los valores p y p* deben ser números reales finitos.")

    e_abs = abs(p - pa)
    if abs(p) > 0.0:
        e_rel = e_abs / abs(p)
        e_pct = e_rel * 100.0
        if e_rel == 0.0:
            cifras = 16
        elif e_rel >= 0.5:
            cifras = 0
        else:
            # Mayor entero t tal que e_rel <= 5 * 10^(-t)
            cifras = max(0, int(math.floor(-math.log10(e_rel / 5.0))))
    else:
        e_rel = None
        e_pct = None
        cifras = None

    return {
        "p_exacto": p,
        "p_aprox": pa,
        "error_abs": e_abs,
        "error_rel": e_rel,
        "error_pct": e_pct,
        "cifras_significativas": cifras,
    }


def aritmetica_k_digitos(valor_str: str, k: int = 4) -> dict:
    """
    Compara corte (truncamiento) y redondeo a k dígitos significativos en base 10:
        ± 0.d1 d2 ... dk × 10^n
    """
    k = int(k)
    if k < 1 or k > 15:
        raise ValueError("El número de dígitos significativos k debe estar entre 1 y 15.")
    try:
        dec = Decimal(str(valor_str).strip())
    except Exception as exc:
        raise ValueError(f"No se pudo interpretar '{valor_str}' como número decimal.") from exc
    if not dec.is_finite():
        raise ValueError("El valor ingresado debe ser finito.")

    if dec == 0:
        cero = {"valor": Decimal("0"), "error_abs": 0.0, "error_rel": 0.0, "texto": "0"}
        return {"original": dec, "k": k, "corte": cero, "redondeo": cero}

    # Exponente en notación normalizada 0.d1...dk × 10^n  =>  n = adjusted() + 1
    exp_norm = dec.adjusted() + 1
    cuanto = Decimal(1).scaleb(exp_norm - k)

    res = {"original": dec, "k": k}
    for nombre, modo in (("corte", ROUND_DOWN), ("redondeo", ROUND_HALF_UP)):
        aprox = dec.quantize(cuanto, rounding=modo)
        e_abs = float(abs(dec - aprox))
        e_rel = float(abs(dec - aprox) / abs(dec))
        res[nombre] = {
            "valor": aprox,
            "error_abs": e_abs,
            "error_rel": e_rel,
            "texto": f"{aprox:.{max(k - 1, 0)}e}",
        }
    return res
