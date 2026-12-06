"""
RESOLVEDOR DE ENTALPÍA (LEY DE HESS)

Reglas de escritura:
    flecha      >          suma   +          entalpía   ;  valor en kJ
    - Primero va la ecuación a resolver (SIN entalpía).
    - Después, las ecuaciones conocidas, cada una con su ΔH en kJ (ej: H + Cl2 > HCl2 ; -340).
    - Mayúsculas o minúsculas: da igual (hcl3, HCL3, HCl3).
    - Subíndices con números normales: Cl2, H2O, Ca(OH)2.
    - No hace falta balancear: el programa balancea solo.
    - Opcional: estado físico, ej. H2O(l), CO2(g).
"""

import io
import re
from contextlib import redirect_stdout
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache, reduce
from math import gcd, lcm

import periodictable as pt
import streamlit as st
import sympy as sp

ELEMENTOS = {el.symbol for el in pt.elements if el.number > 0}
POR_MINUS = {s.lower(): s for s in ELEMENTOS}
COMUNES = set(
    "H He Li B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Ti Cr Mn Fe Ni "
    "Cu Zn Br Ag I Ba Au Hg Pb".split()
)

_SUB = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")
_DESUB = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")
_ESTADO = re.compile(r"\((s|l|g|aq)\)$", re.I)

EJEMPLO_OBJETIVO = "2H + 3Cl2 > 2HCl3"
EJEMPLO_DATOS = "H + Cl2 > HCl2 ; -340\n2HCl3 > HCl2 + Cl2 ; 190"


def bonito(especie: str) -> str:
    return re.sub(r"(?<=[A-Za-z\)])\d+", lambda m: m.group().translate(_SUB), especie)


def fmt_coef(c: Fraction) -> str:
    return str(c.numerator) if c.denominator == 1 else f"{c.numerator}/{c.denominator}"


def fmt_num(valor: Fraction) -> str:
    if valor.denominator == 1:
        return f"{valor.numerator}"
    return f"{valor.numerator}/{valor.denominator} ({float(valor):.10g})"


def fmt_dh(valor: Fraction) -> str:
    return f"{fmt_num(valor)} kJ"


def _term(esp: str, c: Fraction) -> str:
    return bonito(esp) if c == 1 else f"{fmt_coef(c)} {bonito(esp)}"


def fmt_lado(lado: dict[str, Fraction]) -> str:
    return " + ".join(_term(e, c) for e, c in lado.items()) or "∅"


def tachar(texto: str) -> str:
    return "".join(ch + "\u0336" for ch in texto)


def ancho(texto: str) -> int:
    return len(texto.replace("\u0336", ""))


@lru_cache(maxsize=None)
def _segmentaciones(s: str) -> list[list[str]]:
    if not s:
        return [[]]
    res: list[list[str]] = []
    for n in (1, 2):
        if len(s) >= n and s[:n] in POR_MINUS:
            for resto in _segmentaciones(s[n:]):
                res.append([POR_MINUS[s[:n]]] + resto)
    return res


def _puntaje(seg: list[str]) -> tuple[int, int]:
    return (sum(1 for e in seg if e not in COMUNES), len(seg))


def parse_especie(crudo: str, atomos_db: dict[str, dict[str, int]]) -> tuple[str, list[str]]:
    avisos: list[str] = []
    texto: str = crudo.replace(" ", "")
    estado = ""
    m = _ESTADO.search(texto)
    if m:
        estado = f"({m.group(1).lower()})"
        texto = texto[: m.start()]
    if not texto:
        raise ValueError(f"'{crudo}' no es una fórmula.")

    trozos = re.findall(r"[A-Za-z]+|\d+|[()\[\]]", texto)
    if "".join(trozos) != texto:
        raise ValueError(f"No entiendo la fórmula '{crudo}'.")

    letras = "".join(t for t in trozos if t.isalpha())
    mixto = any(c.isupper() for c in letras) and any(c.islower() for c in letras)

    canon = ""
    alternativas: list[str] = []
    for t in trozos:
        if t.isalpha():
            seg: list[str] | None = None
            if mixto:
                toks = re.findall(r"[A-Z][a-z]?", t)
                if "".join(toks) == t and all(x in ELEMENTOS for x in toks):
                    seg = toks
            if seg is None:
                opciones = sorted(_segmentaciones(t.lower()), key=_puntaje)
                if not opciones:
                    raise ValueError(f"'{t}' (en '{crudo}') no corresponde a elementos químicos.")
                seg = opciones[0]
                alternativas += ["".join(o) for o in opciones[1:]]
            canon += "".join(seg)
        else:
            canon += {"[": "(", "]": ")"}.get(t, t)

    try:
        formula = pt.formula(canon)
        atomos = {el.symbol: int(n) for el, n in formula.atoms.items()}
    except Exception:
        raise ValueError(f"La fórmula '{crudo}' no es válida.")

    if alternativas and texto != canon:
        avisos.append(
            f"'{texto}' se leyó como {bonito(canon)} "
            f"(otra lectura posible: {bonito(alternativas[0])}; "
            f"si querías esa, escribe los símbolos con su mayúscula)."
        )
    clave = canon + estado
    atomos_db[clave] = atomos
    return clave, avisos


def parse_lado(texto: str, atomos_db: dict[str, dict[str, int]]) -> tuple[dict[str, Fraction], list[str]]:
    lado: dict[str, Fraction] = {}
    avisos: list[str] = []
    for termino in re.split(r"\s*\+\s*", texto.strip()):
        m = re.match(r"^(\d+(?:[./]\d+)?)?\s*(\S.*)$", termino.strip())
        if not m:
            raise ValueError(f"No entiendo el término '{termino}'.")
        coef = Fraction(m.group(1)) if m.group(1) else Fraction(1)
        clave, av = parse_especie(m.group(2), atomos_db)
        avisos += av
        lado[clave] = lado.get(clave, Fraction(0)) + coef
    return lado, avisos


def _atomos_lado(lado: dict[str, Fraction], atomos_db: dict[str, dict[str, int]]) -> dict[str, Fraction]:
    total: dict[str, Fraction] = {}
    for esp, c in lado.items():
        for el, n in atomos_db[esp].items():
            total[el] = total.get(el, Fraction(0)) + n * c
    return total


def balancear(
    izq: dict[str, Fraction],
    der: dict[str, Fraction],
    atomos_db: dict[str, dict[str, int]],
) -> tuple[dict[str, Fraction], dict[str, Fraction]]:
    if set(izq) & set(der):
        raise ValueError("Una misma sustancia aparece en ambos lados; escribe la ecuación neta.")
    especies = list(izq) + list(der)
    elems = sorted({e for k in especies for e in atomos_db[k]})

    ai, ad = _atomos_lado(izq, atomos_db), _atomos_lado(der, atomos_db)
    solo = [e for e in elems if (e in ai) != (e in ad)]
    if solo:
        raise ValueError(
            f"No se puede balancear: el elemento {', '.join(solo)} "
            f"aparece solo en un lado de la ecuación."
        )

    M = sp.Matrix(
        [[(1 if k in izq else -1) * atomos_db[k].get(e, 0) for k in especies] for e in elems]
    )
    ns = M.nullspace()
    if not ns:
        raise ValueError("No se pudo balancear esa ecuación (revisa las fórmulas).")
    if len(ns) > 1:
        raise ValueError(
            "Esa ecuación se puede balancear de varias formas; escríbela ya con sus coeficientes."
        )
    v = ns[0]
    v = v * lcm(*[int(x.q) for x in v])
    g = reduce(gcd, [abs(int(x)) for x in v])
    v = [int(x) // g for x in v]
    if all(x < 0 for x in v):
        v = [-x for x in v]
    if any(x <= 0 for x in v):
        raise ValueError("No se pudo balancear con coeficientes positivos (revisa las fórmulas).")
    n = len(izq)
    return (
        {k: Fraction(x) for k, x in zip(list(izq), v[:n])},
        {k: Fraction(x) for k, x in zip(list(der), v[n:])},
    )


@dataclass
class Reaccion:
    reactivos: dict[str, Fraction]
    productos: dict[str, Fraction]
    dH: Fraction | None = None
    original: tuple[dict[str, Fraction], dict[str, Fraction]] | None = None

    def neto(self) -> dict[str, Fraction]:
        v: dict[str, Fraction] = {}
        for e, c in self.productos.items():
            v[e] = v.get(e, Fraction(0)) + c
        for e, c in self.reactivos.items():
            v[e] = v.get(e, Fraction(0)) - c
        return v

    def escalada(self, f: Fraction) -> "Reaccion":
        r, p = (self.reactivos, self.productos) if f >= 0 else (self.productos, self.reactivos)
        nuevo_dh = None if self.dH is None else self.dH * f
        return Reaccion(
            {e: c * abs(f) for e, c in r.items()},
            {e: c * abs(f) for e, c in p.items()},
            nuevo_dh,
        )

    def texto(self) -> str:
        return f"{fmt_lado(self.reactivos)} → {fmt_lado(self.productos)}"


def _normalizar(texto: str) -> str:
    return texto.translate(_DESUB).replace("−", "-").replace("–", "-").strip()


def parse_reaccion(
    linea: str,
    con_dH: bool,
    atomos_db: dict[str, dict[str, int]],
) -> tuple[Reaccion, list[str]]:
    linea = _normalizar(linea)
    partes = linea.split(";", 1)
    dH: Fraction | None = None
    if len(partes) == 2:
        valor = re.sub(r"^(?:Δ|d)?h\s*=?\s*", "", partes[1].strip(), flags=re.I)
        valor = re.sub(r"\s*kj(?:/mol)?\s*$", "", valor, flags=re.I).replace(",", ".")
        try:
            dH = Fraction(valor)
        except (ValueError, ZeroDivisionError):
            raise ValueError(
                f"No entiendo la entalpía '{partes[1].strip()}'. "
                f"Escribe solo el número después de ';'  (ej: ; -340)"
            )
    if con_dH and dH is None:
        raise ValueError("Falta la entalpía. Escríbela después de ';'  (ej:  H + Cl2 > HCl2 ; -340)")

    lados = re.split(r"\s*(?:->|=>|→|>|=)\s*", partes[0])
    if len(lados) != 2 or not lados[0].strip() or not lados[1].strip():
        raise ValueError("Escribe la ecuación con una flecha '>' y algo a cada lado.")

    izq, av1 = parse_lado(lados[0], atomos_db)
    der, av2 = parse_lado(lados[1], atomos_db)
    avisos = av1 + av2

    if _atomos_lado(izq, atomos_db) == _atomos_lado(der, atomos_db):
        return Reaccion(izq, der, dH), avisos
    nizq, nder = balancear(izq, der, atomos_db)
    return Reaccion(nizq, nder, dH, original=(izq, der)), avisos


def resolver(objetivo: Reaccion, datos: list[Reaccion]) -> tuple[list[Fraction], Fraction, bool]:
    especies: list[str] = []
    for r in [objetivo] + datos:
        for e in r.neto():
            if e not in especies:
                especies.append(e)

    def rat(x: Fraction):
        return sp.Rational(x.numerator, x.denominator)

    A = sp.Matrix([[rat(r.neto().get(e, Fraction(0))) for r in datos] for e in especies])
    b = sp.Matrix([rat(objetivo.neto().get(e, Fraction(0))) for e in especies])
    try:
        sol, libres = A.gauss_jordan_solve(b)
    except ValueError:
        raise ValueError(
            "Con esas ecuaciones NO se puede llegar a la ecuación a resolver "
            "(falta alguna ecuación o alguna sustancia no coincide)."
        )
    hay_libres = len(libres) > 0
    if hay_libres:
        sol = sol.subs({p: 0 for p in libres})
    coefs = [Fraction(int(x.p), int(x.q)) for x in sol]
    dH_total = sum(
        (c * (r.dH if r.dH is not None else Fraction(0)) for c, r in zip(coefs, datos)),
        Fraction(0),
    )
    return coefs, dH_total, hay_libres


def lado_visual(lado: dict[str, Fraction], canc: dict[str, Fraction]) -> str:
    partes: list[str] = []
    for esp, c in lado.items():
        a = canc.get(esp, Fraction(0))
        if a == 0:
            partes.append(_term(esp, c))
        elif a >= c:
            partes.append(tachar(_term(esp, c)))
        else:
            partes.append(tachar(_term(esp, a)) + " + " + _term(esp, c - a))
    return " + ".join(partes)


def generar_explicacion(
    objetivo: Reaccion,
    datos: list[Reaccion],
    coefs: list[Fraction],
    dH_total: Fraction,
    hay_libres: bool,
) -> str:
    buf = io.StringIO()
    with redirect_stdout(buf):
        print("=" * 72)
        print(" EXPLICACIÓN PASO A PASO")
        print("=" * 72)

        print("\nPaso 1. Escribir la ecuación a resolver y lo que sabemos")
        print(f"  Ecuación a resolver:   {objetivo.texto()}")
        print("  (se busca su ΔH, que se obtiene combinando las ecuaciones que se saben)")
        print("  Sabiendo:")
        for i, r in enumerate(datos, 1):
            dh_dato = r.dH if r.dH is not None else Fraction(0)
            print(f"     ({i})  {r.texto():<32} ΔH = {fmt_dh(dh_dato)}")

        print("\nPaso 2. Balancear las ecuaciones (contar átomos de cada lado)")
        hubo = False
        todas = [("ecuación a resolver", objetivo)] + [(f"({i})", r) for i, r in enumerate(datos, 1)]
        for nombre, r in todas:
            if r.original:
                hubo = True
                print(
                    f"  • {nombre}: {fmt_lado(r.original[0])} → {fmt_lado(r.original[1])}"
                    f"   (no estaba balanceada)"
                )
                print(f"      balanceada: {r.texto()}")
        if hubo:
            print("  Se balanceó con los números enteros más pequeños (fracciones exactas).")
        else:
            print("  ✔ Todas las ecuaciones ya estaban balanceadas.")

        print("\nPaso 3. Decidir qué hacer con cada ecuación")
        for i, c in enumerate(coefs, 1):
            m = abs(c)
            if c == 0:
                print(f"  • ({i}) no se necesita.")
            elif c == 1:
                print(f"  • ({i}) se deja igual.")
            elif c > 0:
                print(f"  • ({i}) se multiplica por {fmt_coef(c)}  (coeficientes y ΔH).")
            else:
                extra = "" if m == 1 else f" y se multiplica por {fmt_coef(m)}"
                print(f"  • ({i}) se VOLTEA{extra}: se invierte de izquierda a derecha para")
                print("        acomodar las sustancias en el lado que toca. Al voltear,")
                print("        cambia el signo de ΔH.")
        if hay_libres:
            print("  Aviso: los datos permiten varias combinaciones; se eligió la más simple.")

        usadas = [(c, r) for c, r in zip(coefs, datos) if c != 0]
        esc = [r.escalada(c) for c, r in usadas]

        print("\nPaso 4. Ecuaciones ya modificadas")
        for (c, r), e in zip(usadas, esc):
            dh_orig = r.dH if r.dH is not None else Fraction(0)
            dh_esc = e.dH if e.dH is not None else Fraction(0)
            nota = "" if c == 1 else f"   ({fmt_num(dh_orig)} × {fmt_coef(c)})"
            print(f"     {e.texto():<32} ΔH = {fmt_dh(dh_esc)}{nota}")

        izq: dict[str, Fraction] = {}
        der: dict[str, Fraction] = {}
        for e in esc:
            for k, c in e.reactivos.items():
                izq[k] = izq.get(k, Fraction(0)) + c
            for k, c in e.productos.items():
                der[k] = der.get(k, Fraction(0)) + c
        cancelado = {k: min(izq[k], der[k]) for k in izq if k in der}
        rest_i, rest_d = dict(cancelado), dict(cancelado)
        canc: list[tuple[dict[str, Fraction], dict[str, Fraction]]] = []
        for e in esc:
            cr: dict[str, Fraction] = {}
            cp: dict[str, Fraction] = {}
            for k, c in e.reactivos.items():
                a = min(c, rest_i.get(k, Fraction(0)))
                if a:
                    cr[k] = a
                    rest_i[k] -= a
            for k, c in e.productos.items():
                a = min(c, rest_d.get(k, Fraction(0)))
                if a:
                    cp[k] = a
                    rest_d[k] -= a
            canc.append((cr, cp))

        filas = [
            (
                lado_visual(e.reactivos, cr),
                lado_visual(e.productos, cp),
                fmt_dh(e.dH if e.dH is not None else Fraction(0)),
            )
            for e, (cr, cp) in zip(esc, canc)
        ]
        col_ecuacion = max(ancho(f"{a} → {b}") for a, b, _ in filas) + 3

        print("\nPaso 5. Sumar las ecuaciones y eliminar lo que se repite")
        for k, (a, b, dh) in enumerate(filas):
            txt = f"{a} → {b}"
            pad = " " * max(1, col_ecuacion - ancho(txt))
            print(f"   {'+' if k else ' '}  {txt}{pad}ΔH = {dh}")

        izq_f = {
            k: c - cancelado.get(k, Fraction(0))
            for k, c in izq.items()
            if c - cancelado.get(k, Fraction(0)) != 0
        }
        der_f = {
            k: c - cancelado.get(k, Fraction(0))
            for k, c in der.items()
            if c - cancelado.get(k, Fraction(0)) != 0
        }
        final = Reaccion(izq_f, der_f, dH_total)
        final_txt = final.texto()
        final_pad = " " * max(1, col_ecuacion - ancho(final_txt))
        print("      " + "-" * (col_ecuacion + 28))
        print(f"      {final_txt}{final_pad}ΔH = {fmt_dh(dH_total)}")

        if any(c > 0 for c in cancelado.values()):
            for k, c in cancelado.items():
                if c > 0:
                    total_i = izq.get(k, Fraction(0))
                    total_d = der.get(k, Fraction(0))
                    if total_i != total_d:
                        quedan = abs(total_i - total_d)
                        print(
                            f"  • Se cancelan {fmt_coef(c)} de {bonito(k)} "
                            f"(de {fmt_coef(max(total_i, total_d))} se eliminan {fmt_coef(c)} y quedan {fmt_coef(quedan)})."
                        )
                    else:
                        print(f"  • Se elimina {_term(k, c)}: aparece igual en ambos lados (es un intermedio).")
        else:
            print("  • No había nada que eliminar.")

        ok = {k: v for k, v in final.neto().items() if v != 0} == {
            k: v for k, v in objetivo.neto().items() if v != 0
        }
        print(f"  • Comparada con la ecuación a resolver: {'✔ coincide' if ok else '✘ NO coincide'}.")

        print("\nPaso 6. Sumar las entalpías")
        suma = " + ".join(f"({fmt_num(e.dH if e.dH is not None else Fraction(0))})" for e in esc)
        print(f"      ΔH = {suma} = {fmt_dh(dH_total)}")
        print(f"\n  ✔ Respuesta:  {objetivo.texto()}    ΔH = {fmt_dh(dH_total)}")
    return buf.getvalue()


def main() -> None:
    st.set_page_config(page_title="Resolvedor de Entalpía - Ley de Hess", layout="wide")
    st.title("Resolvedor de Entalpía (Ley de Hess)")

    with st.expander("Cómo escribir las ecuaciones"):
        st.markdown(
            """
            * **Flecha:** `>` (o `->`, `=>`, `→`, `=`)
            * **Suma:** `+`
            * **Entalpía:** `;` seguido del valor en **kJ** (ej. `H + Cl2 > HCl2 ; -340`)
            * **Ecuación a resolver:** va arriba y **sin entalpía** (ej. `2H + 3Cl2 > 2HCl3`)
            * **Mayúsculas/minúsculas y subíndices:** acepta `hcl3`, `HCL3`, `HCl3`, `Ca(OH)2` y balancea automáticamente
            * **Estado físico (opcional):** `H2O(l)`, `CO2(g)`, `(s)`, `(aq)`
            """
        )

    if "objetivo_input" not in st.session_state:
        st.session_state.objetivo_input = EJEMPLO_OBJETIVO
    if "datos_input" not in st.session_state:
        st.session_state.datos_input = EJEMPLO_DATOS

    col_btn1, col_btn2, _ = st.columns([1, 1, 4])
    with col_btn1:
        if st.button("Cargar ejemplo"):
            st.session_state.objetivo_input = EJEMPLO_OBJETIVO
            st.session_state.datos_input = EJEMPLO_DATOS
            st.rerun()
    with col_btn2:
        if st.button("Limpiar"):
            st.session_state.objetivo_input = ""
            st.session_state.datos_input = ""
            st.rerun()

    objetivo_str = st.text_input(
        "Ecuación a resolver (sin entalpía)",
        key="objetivo_input",
    )
    datos_str = st.text_area(
        "Ecuaciones conocidas con su ΔH en kJ (una por línea)",
        key="datos_input",
        height=130,
    )
    ver_pasos = st.checkbox("Mostrar explicación paso a paso", value=True)

    if st.button("Resolver", type="primary"):
        atomos_db: dict[str, dict[str, int]] = {}
        avisos_totales: list[str] = []
        try:
            if not objetivo_str.strip():
                raise ValueError("Escribe la ecuación a resolver.")
            objetivo, av_obj = parse_reaccion(objetivo_str, False, atomos_db)
            if objetivo.dH is not None:
                avisos_totales.append(
                    "La ecuación a resolver no necesita ΔH: es lo que se va a calcular (se ignora)."
                )
                objetivo.dH = None
            avisos_totales.extend(av_obj)

            lineas_datos = [ln.strip() for ln in datos_str.splitlines() if ln.strip()]
            if not lineas_datos:
                raise ValueError("Escribe al menos una ecuación conocida con su ΔH.")
            datos: list[Reaccion] = []
            for ln in lineas_datos:
                r_dato, av_dato = parse_reaccion(ln, True, atomos_db)
                avisos_totales.extend(av_dato)
                datos.append(r_dato)

            coefs, dH_total, hay_libres = resolver(objetivo, datos)
        except ValueError as err:
            st.error(f"✘ {err}")
            return

        for av in avisos_totales:
            st.warning(f"⚠ {av}")

        st.subheader("Resultado")
        st.markdown(f"**Ecuación:** `{objetivo.texto()}`")
        st.markdown(f"**ΔH = {fmt_dh(dH_total)}**")
        if dH_total < 0:
            st.info("→ Reacción **EXOTÉRMICA** (libera energía).")
        elif dH_total > 0:
            st.info("→ Reacción **ENDOTÉRMICA** (absorbe energía).")
        else:
            st.info("→ ΔH = 0: no hay intercambio neto de calor.")

        if ver_pasos:
            st.code(generar_explicacion(objetivo, datos, coefs, dH_total, hay_libres), language=None)


if __name__ == "__main__":
    main()