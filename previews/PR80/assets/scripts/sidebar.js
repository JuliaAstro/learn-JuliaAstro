const sidebar = document.querySelector("#pages-sidebar")
const layout = document.querySelector("#pages-layout")
const navtoggle = document.querySelector("#toggle-nav")

document.querySelector("#toggle-nav").addEventListener("click", function (e) {
    console.log(e)
    layout.classList.toggle("pages_show_sidebar")
    e.stopPropagation()
})

window.addEventListener("click", function (e) {
    if (!sidebar.contains(e.target) && !navtoggle.contains(e.target)) {
        layout.classList.remove("pages_show_sidebar")
    }
})

console.info("zzzz")
console.info(layout)

// Typing in the search box is not typing in the notebook. On notebook pages, Pluto listens to every
// keydown on the document, and wiggles its "Edit or run this notebook" button at any typing.
// (Stopping the event here doesn't stop the input itself, or Enter submitting the search.)
document.querySelector("#pp-search input").addEventListener("keydown", (e) => e.stopPropagation())

// Every sidebar link is a full page load, which resets the sidebar's own scroll
// position. Remember it when leaving a page and put it back on the next one.
const scroll_key = "pages-sidebar-scroll"
sidebar.scrollTop = Number(sessionStorage.getItem(scroll_key))
window.addEventListener("pagehide", () => sessionStorage.setItem(scroll_key, sidebar.scrollTop))
