import { h, render } from "preact"
import { Quiz } from "../study/Quiz"
import { CardiacCycle, RenalConcentration, Ventilation } from "../study/Physiology"

const models = new Map([
  ["cardiac", CardiacCycle],
  ["renal", RenalConcentration],
  ["ventilation", Ventilation],
])

// Quartz morphs the existing body on navigation. Unmount before it reuses any nodes.
document.addEventListener("nav", () => {
  const mounts = document.querySelectorAll<HTMLElement>(
    "article [data-quiz], article [data-physiology]",
  )
  for (const mount of mounts) {
    const { quiz, chapter, physiology } = mount.dataset
    const model = models.get(physiology ?? "")
    if (quiz) {
      render(
        h(Quiz, { src: new URL(quiz, document.baseURI).href, chapter: Number(chapter) || 0 }),
        mount,
      )
    } else if (model) {
      render(h(model, {}), mount)
    }
    window.addCleanup(() => render(null, mount))
  }
})
