import { useEffect, useRef, useState } from "preact/hooks"

interface Question {
  id: string
  chapter: number
  stem: string
  options: { id: string; text: string }[]
  answer: string
  explanation: string
}

interface QuizProps {
  src: string
  chapter?: number
}

type Answers = Record<string, string>
type Progress = { index: number; filter: number; answers: Answers }

// Preserve a practice session across SPA navigation only. Chapter drills are independent
// of the full quiz, and reloading the site discards the answers.
const sessions = new Map<string, Progress>()

export function Quiz({ src, chapter = 0 }: QuizProps) {
  const [questions, setQuestions] = useState<Question[]>()
  useEffect(() => {
    const controller = new AbortController()
    fetch(src, { signal: controller.signal })
      .then(async (response) => {
        if (!response.ok) throw new Error(response.statusText)
        const bank = await response.json()
        const items: Question[] = bank.questions.filter(
          (q: Question) => !chapter || q.chapter === chapter,
        )
        if (!controller.signal.aborted) setQuestions(items)
      })
      .catch(() => {
        if (!controller.signal.aborted) setQuestions([])
      })
    return () => controller.abort()
  }, [src, chapter])

  if (!questions) return null
  if (!questions.length) return <p role="status">练习暂时无法加载，请使用综合题库中的文字版。</p>
  return <Practice items={questions} session={src + "#" + chapter} fixed={!!chapter} />
}

function Practice({
  items,
  session,
  fixed,
}: {
  items: Question[]
  session: string
  fixed: boolean
}) {
  const initial: Progress = { index: 0, filter: 0, answers: {} }
  const [state, setState] = useState(sessions.get(session) ?? initial)
  const [report, setReport] = useState(false)
  const stem = useRef<HTMLDivElement>(null)
  const { index, filter, answers } = state
  const chapters = [...new Set(items.map((q) => q.chapter))]
  const questions = filter ? items.filter((q) => q.chapter === filter) : items
  const current = questions[index]
  const chosen = answers[current.id]
  const done = questions.filter((q) => answers[q.id])
  const correct = done.filter((q) => answers[q.id] === q.answer)

  function update(next: Progress) {
    sessions.set(session, next)
    setState(next)
  }

  function move(next: number) {
    update({ ...state, index: next })
    setReport(false)
    requestAnimationFrame(() => stem.current?.focus())
  }

  return (
    <section class="study-panel" aria-label={fixed ? "本章练习" : "综合练习"}>
      <div class="study-row">
        <strong>{fixed ? "本章练习" : "综合练习"}</strong>
        {!fixed && (
          <select
            aria-label="按章节筛选"
            value={filter}
            onChange={(e) => {
              update({ ...state, index: 0, filter: Number(e.currentTarget.value) })
              setReport(false)
            }}
          >
            <option value={0}>全部章节</option>
            {chapters.map((ch) => (
              <option key={ch} value={ch}>
                第 {ch} 章
              </option>
            ))}
          </select>
        )}
        <span>
          已答 {done.length} / {questions.length}
        </span>
      </div>
      <progress aria-label="答题进度" value={done.length} max={questions.length} />
      <div ref={stem} tabIndex={-1} class="study-question">
        <small>
          第 {index + 1} / {questions.length} 题　·　第 {current.chapter} 章　·　{current.id}
        </small>
        <strong>{current.stem}</strong>
      </div>
      <div class="study-options" role="group" aria-label="单选，选择后即判分">
        {current.options.map((option) => (
          <button
            type="button"
            key={option.id}
            aria-pressed={chosen === option.id}
            aria-disabled={!!chosen}
            disabled={!!chosen && chosen !== option.id}
            onClick={() => {
              if (!chosen) update({ ...state, answers: { ...answers, [current.id]: option.id } })
            }}
          >
            <b>{option.id}</b> {option.text}
          </button>
        ))}
      </div>
      <div role="status">
        {chosen && (
          <div class="study-result">
            <strong>
              {chosen === current.answer ? "回答正确" : "回答有误"}，正确答案为 {current.answer}。
            </strong>
            {current.explanation}
          </div>
        )}
      </div>
      <div class="study-actions">
        <button type="button" disabled={!index} onClick={() => move(index - 1)}>
          上一题
        </button>
        <button
          type="button"
          disabled={index === questions.length - 1}
          onClick={() => move(index + 1)}
        >
          下一题
        </button>
        <button type="button" aria-expanded={report} onClick={() => setReport(!report)}>
          {report ? "收起诊断" : "章节诊断"}
        </button>
        <button
          type="button"
          onClick={() => {
            const remaining = { ...answers }
            for (const q of questions) delete remaining[q.id]
            update({ ...state, index: 0, answers: remaining })
            setReport(false)
          }}
        >
          重新开始
        </button>
      </div>
      {report && (
        <div class="study-result" role="status">
          <strong>
            答对 {correct.length} 题，已答 {done.length} 题，未答 {questions.length - done.length}{" "}
            题
          </strong>
          {done.length > 0 && (
            <div>已答正确率 {Math.round((100 * correct.length) / done.length)}%</div>
          )}
          {(filter ? [filter] : chapters).map((ch) => {
            const group = questions.filter((q) => q.chapter === ch)
            const answered = group.filter((q) => answers[q.id])
            const missed = answered.filter((q) => answers[q.id] !== q.answer)
            return (
              <div key={ch}>
                第 {ch} 章　答对 {answered.length - missed.length} / 已答 {answered.length}，未答{" "}
                {group.length - answered.length}
                {missed.length > 0 && " · 回顾 " + missed.map((q) => q.id).join("、")}
              </div>
            )
          })}
          <small>仅统计当前范围。未答题不计入正确率，题量有限，结果仅供复习参考。</small>
        </div>
      )}
    </section>
  )
}
