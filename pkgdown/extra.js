// Connected tabs: selecting a tab also selects every tab with the same label
document.addEventListener("shown.bs.tab", function (event) {
  const clicked = event.target;
  const label = clicked.textContent.trim();
  const top = clicked.getBoundingClientRect().top;

  document.querySelectorAll('.tabset [data-bs-toggle="tab"]').forEach(function (tab) {
    if (tab.textContent.trim() === label && !tab.classList.contains("active")) {
      bootstrap.Tab.getOrCreateInstance(tab).show();
    }
  });

  // keep the clicked tab in place if content above it changed height
  window.scrollBy({
    top: clicked.getBoundingClientRect().top - top,
    behavior: "instant"
  });
});