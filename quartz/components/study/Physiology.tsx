import { useState } from "preact/hooks"

const phases = [
  ["心室充盈", "开", "关", "心房压高于心室压，血液流入心室，心室容积增加。"],
  ["等容收缩", "关", "关", "心室压迅速上升，尚未超过动脉压，心室容积不变。"],
  ["射血", "关", "开", "心室压升高使半月瓣开放，血液流入动脉，心室容积下降。"],
  ["等容舒张", "关", "关", "心室压迅速下降，尚未低于心房压，心室容积不变。"],
]

export function CardiacCycle() {
  const [phase, setPhase] = useState(0)
  const [, atrioventricular, semilunar, effect] = phases[phase]
  return (
    <section class="study-panel" aria-label="心动周期演示">
      <label class="study-row">
        <strong>心动周期</strong>
        <select value={phase} onChange={(e) => setPhase(Number(e.currentTarget.value))}>
          {phases.map(([name], i) => (
            <option value={i} key={name}>
              {name}
            </option>
          ))}
        </select>
      </label>
      <div class="study-result" role="status">
        <strong>
          房室瓣{atrioventricular}　·　半月瓣{semilunar}
        </strong>
        <div>{effect}</div>
      </div>
    </section>
  )
}

export function RenalConcentration() {
  const [adh, setAdh] = useState(1)
  const [gradient, setGradient] = useState(true)
  const effect =
    adh === 0
      ? "集合管细胞顶膜上的 AQP2 较少，水通透性低，尿液倾向于多而稀。"
      : !gradient
        ? "即使 ADH 提高集合管水通透性，缺少髓质高渗梯度也会限制水的重吸收，尿液浓缩能力下降。"
        : adh === 2
          ? "集合管细胞顶膜上的 AQP2 增多，髓质高渗梯度促进水重吸收，尿液倾向于少而浓。"
          : "两项条件都具备，水重吸收适中。实际尿渗透压还受溶质负荷等因素影响。"
  return (
    <section class="study-panel" aria-label="尿液浓缩演示">
      <label class="study-row">
        <strong>抗利尿激素（ADH）水平</strong>
        <select value={adh} onChange={(e) => setAdh(Number(e.currentTarget.value))}>
          <option value={0}>低</option>
          <option value={1}>正常</option>
          <option value={2}>高</option>
        </select>
      </label>
      <label class="study-toggle">
        <input
          type="checkbox"
          checked={gradient}
          onChange={(e) => setGradient(e.currentTarget.checked)}
        />
        髓质高渗梯度存在
      </label>
      <div class="study-result" role="status">
        {effect}
      </div>
    </section>
  )
}

export function Ventilation() {
  const [tidal, setTidal] = useState(500)
  const [rate, setRate] = useState(12)
  const [dead, setDead] = useState(150)
  const total = (tidal * rate) / 1000
  const alveolar = (Math.max(0, tidal - dead) * rate) / 1000
  return (
    <section class="study-panel" aria-label="肺泡通气量计算">
      <strong>肺泡通气量计算</strong>
      <label>
        潮气量 VT　<output>{tidal} mL</output>
        <input
          type="range"
          min="200"
          max="1000"
          step="25"
          value={tidal}
          onInput={(e) => setTidal(e.currentTarget.valueAsNumber)}
        />
      </label>
      <label>
        呼吸频率 f　<output>{rate} 次/min</output>
        <input
          type="range"
          min="6"
          max="40"
          value={rate}
          onInput={(e) => setRate(e.currentTarget.valueAsNumber)}
        />
      </label>
      <label>
        无效腔 VD　<output>{dead} mL</output>
        <input
          type="range"
          min="50"
          max="200"
          step="10"
          value={dead}
          onInput={(e) => setDead(e.currentTarget.valueAsNumber)}
        />
      </label>
      <div class="study-result" role="status">
        <div>每分通气量 {total.toFixed(2)} L/min</div>
        <strong>肺泡通气量 {alveolar.toFixed(2)} L/min</strong>
        <progress aria-label="肺泡通气量占每分通气量的比例" max={total} value={alveolar} />
        有效通气占比 {Math.round((100 * alveolar) / total)}%
      </div>
    </section>
  )
}
