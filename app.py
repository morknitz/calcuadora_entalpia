import re
from dataclasses import dataclass
from fractions import Fraction

import streamlit as st

st.set_page_config(
    page_title="Resolvedor de Entalpía — Ley de Hess",
    page_icon="🔥",
    layout="centered",
)

SUB = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")
DESUB = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")

EJEMPLO_OBJ = "2H + 3Cl2 > 2HCl3"
EJEMPLO_EQ1 = "H + Cl2 > HCl2 ; -340"
EJEMPLO_EQ2 = "2HCl3 > 2HCl2 + Cl2 ; 190"


def formato_formula(formula: str) -> str:
    return re.sub(r"(?<=[A-Za-z\)])\d+", lambda m: m.group().translate(SUB), formula)


def fmt_num(x: Fraction) -> str:
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def fmt_lado(lado: dict[str, Fraction]) -> str:
    partes = []
    for esp, coef in lado.items():
        if coef == 0:
            continue
        f_esp = formato_formula(esp)
        partes.append(f_esp if coef == 1 else f"{fmt_num(coef)} {f_esp}")
    return " + ".join(partes) if partes else "0"


@dataclass
class Reaccion:
    reactivos: dict[str, Fraction]
    productos: dict[str, Fraction]
    dh: Fraction | None = None

    def escalar(self, factor: Fraction) -> "Reaccion":
        if factor < 0:
            r, p = self.productos, self.reactivos
        else:
            r, p = self.reactivos, self.productos
        mag = abs(factor)
        nuevo_dh = None if self.dh is None else self.dh * factor
        return Reaccion(
            {e: c * mag for e, c in r.items() if c * mag != 0},
            {e: c * mag for e, c in p.items() if c * mag != 0},
            nuevo_dh,
        )

    def texto(self, con_dh: bool = False) -> str:
        base = f"{fmt_lado(self.reactivos)} → {fmt_lado(self.productos)}"
        if con_dh and self.dh is not None:
            return f"{base} : ΔH = {fmt_num(self.dh)} [kJ]"
        return base


def parse_lado(texto: str) -> dict[str, Fraction]:
    lado: dict[str, Fraction] = {}
    for trozo in re.split(r"\s*\+\s*", texto.strip()):
        if not trozo:
            continue
        m = re.match(r"^(\d+(?:[./]\d+)?)?\s*([A-Za-z][A-Za-z0-9()]*)$", trozo.strip())
        if not m:
            raise ValueError(f"Término no válido: '{trozo}'")
        coef = Fraction(m.group(1)) if m.group(1) else Fraction(1)
        esp = m.group(2)
        lado[esp] = lado.get(esp, Fraction(0)) + coef
    if not lado:
        raise ValueError("Faltan sustancias en un lado de la ecuación")
    return lado


def parse_reaccion(linea: str, pedir_dh: bool = False) -> Reaccion:
    limpia = linea.translate(DESUB).replace("−", "-").replace("–", "-").strip()
    if not limpia:
        raise ValueError("La ecuación no puede estar vacía.")

    dh: Fraction | None = None
    if ";" in limpia:
        eq_str, dh_str = limpia.split(";", 1)
        dh_limpio = re.sub(r"^(?:Δ|d)?h\s*=?\s*", "", dh_str.strip(), flags=re.I)
        dh_limpio = re.sub(r"\s*\[?kj(?:/mol)?\]?\s*$", "", dh_limpio, flags=re.I).replace(",", ".")
        try:
            dh = Fraction(dh_limpio)
        except (ValueError, ZeroDivisionError):
            raise ValueError(f"ΔH no válida en '{dh_str.strip()}'.")
    else:
        eq_str = limpia

    if pedir_dh and dh is None:
        raise ValueError("Escribe la entalpía después de ';', por ejemplo: H + Cl2 > HCl2 ; -340")

    lados = re.split(r"\s*(?:->|=>|→|>|=)\s*", eq_str.strip())
    if len(lados) != 2:
        raise ValueError("Separa reactivos y productos con '>' o '->'")

    return Reaccion(
        reactivos=parse_lado(lados[0]),
        productos=parse_lado(lados[1]),
        dh=dh,
    )


def ajustar_como_libreta(objetivo: Reaccion, eq1: Reaccion, eq2: Reaccion):
    intermedios = [
        esp
        for esp in set(eq1.reactivos) | set(eq1.productos)
        if (esp in eq2.reactivos or esp in eq2.productos)
        and esp not in objetivo.reactivos
        and esp not in objetivo.productos
    ]

    if not intermedios:
        intermedios = [
            esp
            for esp in set(eq1.reactivos) | set(eq1.productos)
            if esp in eq2.reactivos or esp in eq2.productos
        ]

    f1 = Fraction(1)
    f2 = Fraction(1)

    if intermedios:
        inter = intermedios[0]

        fijado = False
        for esp, meta in objetivo.reactivos.items():
            if esp in eq1.reactivos and esp not in eq2.reactivos and esp not in eq2.productos:
                f1 = meta / eq1.reactivos[esp]
                fijado = True
                break
            if esp in eq1.productos and esp not in eq2.reactivos and esp not in eq2.productos:
                f1 = -(meta / eq1.productos[esp])
                fijado = True
                break
            if esp in eq2.reactivos and esp not in eq1.reactivos and esp not in eq1.productos:
                f2 = meta / eq2.reactivos[esp]
                fijado = True
                break
            if esp in eq2.productos and esp not in eq1.reactivos and esp not in eq1.productos:
                f2 = -(meta / eq2.productos[esp])
                fijado = True
                break

        if not fijado:
            for esp, meta in objetivo.productos.items():
                if esp in eq1.productos and esp not in eq2.reactivos and esp not in eq2.productos:
                    f1 = meta / eq1.productos[esp]
                    fijado = True
                    break
                if esp in eq1.reactivos and esp not in eq2.reactivos and esp not in eq2.productos:
                    f1 = -(meta / eq1.reactivos[esp])
                    fijado = True
                    break
                if esp in eq2.productos and esp not in eq1.reactivos and esp not in eq1.productos:
                    f2 = meta / eq2.productos[esp]
                    fijado = True
                    break
                if esp in eq2.reactivos and esp not in eq1.reactivos and esp not in eq1.productos:
                    f2 = -(meta / eq2.reactivos[esp])
                    fijado = True
                    break

        r1_tmp = eq1.escalar(f1)

        neto1 = r1_tmp.productos.get(inter, Fraction(0)) - r1_tmp.reactivos.get(inter, Fraction(0))
        if neto1 != 0:
            if neto1 > 0:
                if eq2.reactivos.get(inter, Fraction(0)) != 0:
                    f2 = neto1 / eq2.reactivos[inter]
                elif eq2.productos.get(inter, Fraction(0)) != 0:
                    f2 = -(neto1 / eq2.productos[inter])
            else:
                necesario = abs(neto1)
                if eq2.productos.get(inter, Fraction(0)) != 0:
                    f2 = necesario / eq2.productos[inter]
                elif eq2.reactivos.get(inter, Fraction(0)) != 0:
                    f2 = -(necesario / eq2.reactivos[inter])

    r1 = eq1.escalar(f1)
    r2 = eq2.escalar(f2)

    tot_r: dict[str, Fraction] = {}
    tot_p: dict[str, Fraction] = {}
    for r in (r1, r2):
        for e, c in r.reactivos.items():
            tot_r[e] = tot_r.get(e, Fraction(0)) + c
        for e, c in r.productos.items():
            tot_p[e] = tot_p.get(e, Fraction(0)) + c

    neto_r: dict[str, Fraction] = {}
    neto_p: dict[str, Fraction] = {}
    for e in set(tot_r) | set(tot_p):
        diff = tot_p.get(e, Fraction(0)) - tot_r.get(e, Fraction(0))
        if diff > 0:
            neto_p[e] = diff
        elif diff < 0:
            neto_r[e] = abs(diff)

    dh_total = (r1.dh or Fraction(0)) + (r2.dh or Fraction(0))
    return f1, f2, r1, r2, neto_r, neto_p, dh_total


def mostrar_pasos_streamlit(objetivo, eq1, eq2, f1, f2, r1, r2, neto_r, neto_p, dh_total):
    st.divider()
    st.subheader("Paso 1. Ecuación objetivo y ecuaciones conocidas")
    st.markdown(f"- **Objetivo:** `{objetivo.texto()}`")
    st.markdown(f"- **Conocida (1):** `{eq1.texto(con_dh=True)}`")
    st.markdown(f"- **Conocida (2):** `{eq2.texto(con_dh=True)}`")

    st.subheader("Paso 2. Ajuste de cada ecuación")
    for idx, (f, orig, aj) in enumerate([(f1, eq1, r1), (f2, eq2, r2)], 1):
        dh_orig = orig.dh if orig.dh is not None else Fraction(0)
        dh_aj = aj.dh if aj.dh is not None else Fraction(0)
        if f < 0:
            st.markdown(
                f"- **Ecuación ({idx}):** Se **voltea** y se multiplica por `{fmt_num(abs(f))}`. "
                f"ΔH: `({fmt_num(dh_orig)}) × ({fmt_num(f)}) = {fmt_num(dh_aj)} [kJ]`."
            )
        elif f != 1:
            st.markdown(
                f"- **Ecuación ({idx}):** Se **multiplica** por `{fmt_num(f)}`. "
                f"ΔH: `({fmt_num(dh_orig)}) × {fmt_num(f)} = {fmt_num(dh_aj)} [kJ]`."
            )
        else:
            st.markdown(
                f"- **Ecuación ({idx}):** Se **deja igual** (factor = `1`), ΔH = `{fmt_num(dh_aj)} [kJ]`."
            )
        st.code(aj.texto(con_dh=True), language=None)

    tot_r: dict[str, Fraction] = {}
    tot_p: dict[str, Fraction] = {}
    for r in (r1, r2):
        for e, c in r.reactivos.items():
            tot_r[e] = tot_r.get(e, Fraction(0)) + c
        for e, c in r.productos.items():
            tot_p[e] = tot_p.get(e, Fraction(0)) + c

    st.subheader("Paso 3. Suma de reactivos y productos antes de cancelar")
    st.markdown(f"- **Reactivos sumados:** `{fmt_lado(tot_r)}`")
    st.markdown(f"- **Productos sumados:** `{fmt_lado(tot_p)}`")

    st.subheader("Paso 4. Cancelación de sustancias repetidas")
    cancelaciones = []
    for e in sorted(set(tot_r) | set(tot_p)):
        cr = tot_r.get(e, Fraction(0))
        cp = tot_p.get(e, Fraction(0))
        canc = min(cr, cp)
        if canc > 0:
            f_esp = formato_formula(e)
            if cr == cp:
                cancelaciones.append(
                    f"- `{fmt_num(canc)} {f_esp}` aparece igual en ambos lados y se elimina."
                )
            else:
                lado_mayor = "reactivos" if cr > cp else "productos"
                restante = abs(cr - cp)
                cancelaciones.append(
                    f"- De `{f_esp}` se cancelan `{fmt_num(canc)}`; quedan `{fmt_num(restante)} {f_esp}` en **{lado_mayor}**."
                )
    if cancelaciones:
        st.markdown("\n".join(cancelaciones))
    else:
        st.markdown("- No hay sustancias repetidas en ambos lados para cancelar.")

    dh1 = r1.dh if r1.dh is not None else Fraction(0)
    dh2 = r2.dh if r2.dh is not None else Fraction(0)
    st.subheader("Paso 5. Entalpía total y comparación")
    st.markdown(f"- **ΔH total:** `({fmt_num(dh1)}) + ({fmt_num(dh2)}) = {fmt_num(dh_total)} [kJ]`")
    st.metric(label="ΔH resultante", value=f"{fmt_num(dh_total)} kJ")
    st.code(f"{fmt_lado(neto_r)} → {fmt_lado(neto_p)} : ΔH = {fmt_num(dh_total)} [kJ]", language=None)

    if neto_r == objetivo.reactivos and neto_p == objetivo.productos:
        st.success("Coincide exactamente con la ecuación objetivo.")
    else:
        st.warning(
            f"La ecuación resultante (`{fmt_lado(neto_r)} → {fmt_lado(neto_p)}`) "
            f"difiere de la ecuación objetivo (`{objetivo.texto()}`)."
        )


def main():
    st.title("Resolvedor de Entalpía (Ley de Hess)")
    st.caption("Ingresa la ecuación objetivo (sin ΔH) y dos ecuaciones conocidas separando el ΔH con `;`.")

    if "obj_input" not in st.session_state:
        st.session_state.obj_input = EJEMPLO_OBJ
        st.session_state.eq1_input = EJEMPLO_EQ1
        st.session_state.eq2_input = EJEMPLO_EQ2

    if st.button("Cargar ejemplo de libreta (-870 kJ)"):
        st.session_state.obj_input = EJEMPLO_OBJ
        st.session_state.eq1_input = EJEMPLO_EQ1
        st.session_state.eq2_input = EJEMPLO_EQ2

    with st.form("hess_form"):
        obj_texto = st.text_input("Ecuación objetivo (sin ΔH)", key="obj_input")
        eq1_texto = st.text_input("Ecuación conocida 1 (con ; ΔH)", key="eq1_input")
        eq2_texto = st.text_input("Ecuación conocida 2 (con ; ΔH)", key="eq2_input")
        resolver = st.form_submit_button("Calcular ΔH")

    if resolver:
        try:
            objetivo = parse_reaccion(obj_texto, pedir_dh=False)
            objetivo.dh = None
            eq1 = parse_reaccion(eq1_texto, pedir_dh=True)
            eq2 = parse_reaccion(eq2_texto, pedir_dh=True)

            f1, f2, r1, r2, neto_r, neto_p, dh_total = ajustar_como_libreta(objetivo, eq1, eq2)
            mostrar_pasos_streamlit(objetivo, eq1, eq2, f1, f2, r1, r2, neto_r, neto_p, dh_total)
        except ValueError as err:
            st.error(f"Error en los datos: {err}")


if __name__ == "__main__":
    main()