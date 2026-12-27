// Filter the existing toctree so search, links and navigation share one list.
document.addEventListener("DOMContentLoaded", () => {
  for (const tree of document.querySelectorAll(".gk-catalog, .gk-symbols")) {
    const items = [...tree.querySelectorAll("li")].reverse();
    if (items.length < 8) continue;

    const input = document.createElement("input");
    input.type = "search";
    input.placeholder = tree.classList.contains("gk-symbols")
      ? "Filter by type or namespace"
      : "Filter components";
    input.setAttribute("aria-label", input.placeholder);
    const empty = document.createElement("p");
    empty.textContent = "No matches";
    empty.setAttribute("role", "status");
    empty.hidden = true;
    tree.prepend(input, empty);

    input.addEventListener("input", () => {
      const query = input.value.trim().toLowerCase();
      for (const item of items) {
        const label = item.querySelector("a").textContent.toLowerCase();
        item.hidden = !label.includes(query) && !item.querySelector("li:not([hidden])");
      }
      empty.hidden = items.some(item => !item.hidden);
    });
  }
});
