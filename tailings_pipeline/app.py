import json
import pandas as pd
import streamlit as st

try:
    from .core import SlurryInput, calculate_case, compare_methods, pipe_catalog
except ImportError:
    from core import SlurryInput, calculate_case, compare_methods, pipe_catalog

st.set_page_config(page_title="Пульповод хвостохранилища", page_icon="🧪", layout="wide")
st.title("Расчёт пульпопровода хвостохранилища")
st.caption("РТМ 8-54-87 · таблица Гончарова · сравнение ГОСТ Р 70519-2022 и СТО")

with st.sidebar:
    st.header("Исходные данные")
    queue = st.number_input("Номер очереди", min_value=1, max_value=3, value=1, step=1)
    total_flow = st.number_input("Суммарный расход очереди, м³/ч", min_value=0.001, value=320.271, format="%.3f")
    threads = st.number_input("Одинаковых ниток в очереди", min_value=1, max_value=20, value=1, step=1)
    solids_pct = st.number_input("Твёрдое по массе, %", min_value=0.1, max_value=99.9, value=49.0, format="%.2f")
    density = st.number_input("Плотность твёрдого, кг/м³", min_value=1001.0, value=2590.0, format="%.1f")
    particle_mm = st.number_input("Средняя крупность dср, мм", min_value=0.001, value=0.04, format="%.4f")
    temperature = st.number_input("Температура воды/пульпы, °C", min_value=0.0, max_value=40.0, value=15.0, format="%.1f")
    dn = st.number_input("Наружный диаметр трубы DN/OD, мм", min_value=10.0, value=315.0, format="%.1f")
    wall = st.number_input("Толщина стенки SDR 11, мм", min_value=1.0, value=28.6, format="%.1f")

data = SlurryInput(total_flow, int(threads), solids_pct / 100, density, particle_mm, temperature, dn, wall)
try:
    result = calculate_case(data)
except ValueError as exc:
    st.error(str(exc))
    st.stop()

st.info(f"Очередь {queue}: суммарный расход {total_flow:.3f} м³/ч, ниток {threads}, расход на одну нитку {result.flow_per_thread_m3_h:.3f} м³/ч.")
cols = st.columns(4)
for col, label, value in zip(cols, ["ρп", "Sоб", "Wср", "Re частицы"], [f"{result.slurry_density_kg_m3:.2f} кг/м³", f"{result.solids_volume_fraction:.5f}", f"{result.goncharov_settling_velocity_m_s * 1000:.3f} мм/с", f"{result.particle_reynolds:.5f}"]):
    col.metric(label, value)
for warning in result.warnings:
    st.warning(warning)

st.subheader("Сравнение критических скоростей")
comparison = pd.DataFrame(compare_methods(result))
comparison.columns = ["Метод", "β", "vкр, м/с", "Dкр, мм", "vфакт, м/с", "Запас скорости, %", "Qкр на нитку, м³/ч"]
st.dataframe(comparison, hide_index=True, use_container_width=True)

st.subheader("Расхождение относительно РТМ")
rtm = result.methods[0]
diffs = [{"Метод": item.method, "Δvкр, м/с": item.critical_velocity_m_s - rtm.critical_velocity_m_s, "Δvкр, %": (item.critical_velocity_m_s / rtm.critical_velocity_m_s - 1) * 100, "ΔDкр, мм": item.critical_diameter_mm - rtm.critical_diameter_mm} for item in result.methods]
st.dataframe(pd.DataFrame(diffs), hide_index=True, use_container_width=True)

st.subheader("Подбор типоразмера SDR 11")
catalog = pd.DataFrame(pipe_catalog())
catalog["vфакт, м/с"] = 4 * (result.flow_per_thread_m3_h / 3600) / (3.141592653589793 * (catalog.internal_diameter_mm / 1000) ** 2)
catalog["Проходит по РТМ"] = catalog.internal_diameter_mm.apply(lambda d: result.methods[0].critical_diameter_mm >= d)
st.dataframe(catalog, hide_index=True, use_container_width=True)

payload = {"input": result.input, "flow_per_thread_m3_h": result.flow_per_thread_m3_h, "slurry_density_kg_m3": result.slurry_density_kg_m3, "solids_volume_fraction": result.solids_volume_fraction, "goncharov_settling_velocity_m_s": result.goncharov_settling_velocity_m_s, "warnings": result.warnings, "methods": compare_methods(result)}
st.download_button("Сохранить расчёт JSON", json.dumps(payload, ensure_ascii=False, indent=2), file_name="tailings_pipeline_calculation.json", mime="application/json")
