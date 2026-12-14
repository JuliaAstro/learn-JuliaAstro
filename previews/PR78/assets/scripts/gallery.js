// Filter the homepage gallery (_includes/gallery.jlmd) by the sidebar's tag links and search box.
//
// `?tag=a,b&q=text` shows the tutorials that have any of the selected tags and match the search.
// Matches are sorted by relevance, and each card shows the text around the match over its thumbnail.
// The search runs in the browser with MiniSearch, over the pp_search_data.json that PlutoPages
// writes. Both load on first use (focusing the search box, or a page opened with `?q=`).
//
// A classic (non-module) script placed after the cards, so the tag filter runs before the first
// paint and filtered-out cards never flash.
{
    const MINISEARCH = "https://cdn.jsdelivr.net/npm/minisearch@7.2.0/+esm"

    const gallery = document.querySelector(".pp-gallery")
    const cards = [...gallery.querySelectorAll(".pp-card")]
    const empty = document.querySelector(".pp-gallery-empty")
    // The sidebar's "Clear all tags" link (hidden on every other page) and search box.
    const clear = document.querySelector(".pp-clear-tags")
    const form = document.querySelector("#pp-search")
    const input = form.querySelector("input")

    const state = () => {
        const params = new URLSearchParams(window.location.search)
        return { tags: (params.get("tag") ?? "").split(",").filter(Boolean), q: params.get("q") ?? "" }
    }
    const filter_href = (tags, q) => {
        const parts = []
        // Literal commas between the encoded tags (URLSearchParams would write them as `%2C`).
        if (tags.length) parts.push("tag=" + tags.map(encodeURIComponent).join(","))
        if (q.trim()) parts.push("q=" + encodeURIComponent(q))
        return window.location.pathname + (parts.length ? "?" + parts.join("&") : "")
    }

    // pp_search_data.json has each notebook's source, with code punctuation turned into spaces.
    // Leave out the file header (Pluto's version line and the frontmatter), and put the markdown cells
    // (`md"""..."""`) before the code, so snippets show prose when the match is in both.
    const clean_text = (text) => {
        const body = text.replace(/^.*?\busing InteractiveUtils\b/s, "")
        const prose = [...body.matchAll(/\bmd"""(.*?)"""/gs)].map((m) => m[1].trim())
        const code = body.replace(/\bmd""".*?"""/gs, " ").replace(/"""/g, " ").trim()
        return [...prose, code].join(" · ")
    }

    // The search index, built once from the tutorials that have a card. `loading` is null before the
    // first search, and again if loading failed (the next keystroke tries again).
    let index = null
    let loading = null
    const docs_by_url = {}
    const ensure_index = () =>
        (loading ??= Promise.all([
            fetch(document.head.querySelector("link[rel='pp-search-data']").href).then((r) => r.json()),
            import(MINISEARCH),
        ])
            .then(([search_data, { default: MiniSearch }]) => {
                const urls = new Set(cards.map((card) => card.dataset.url))
                const docs = search_data.filter((doc) => urls.has(doc.url)).map((doc) => ({ ...doc, text: clean_text(doc.text) }))
                index = new MiniSearch({
                    idField: "url",
                    fields: ["title", "description", "tags", "text"],
                    extractField: (doc, field) => (Array.isArray(doc[field]) ? doc[field].join(" ") : String(doc[field] ?? "")),
                    searchOptions: {
                        boost: { title: 4, tags: 3, description: 2 },
                        prefix: true,
                        // A typo per 5 letters, but none in shorter words (`fits` would also match `its`).
                        fuzzy: (term) => (term.length >= 5 ? 0.2 : false),
                        combineWith: "AND",
                    },
                })
                index.addAll(docs)
                for (const doc of docs) docs_by_url[doc.url] = doc
                sync()
            })
            .catch((err) => {
                console.error("Could not load the search index", err)
                loading = null
                sync()
            }))

    const escape_html = (s) => s.replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[c])

    // About 140 characters of `text` around the first whole-word match of `terms`, as HTML with the
    // matches in <mark>; "" if the text has none (e.g. only the title matched).
    const snippet = (text, terms) => {
        if (!text || !terms.length) return ""
        const alts = [...terms].sort((a, b) => b.length - a.length).map((t) => t.replace(/[.*+?^${}()|[\]\\]/g, "\\$&"))
        const re = new RegExp(`(?<![\\p{L}\\p{N}])(${alts.join("|")})(?![\\p{L}\\p{N}])`, "iu")
        const m = re.exec(text)
        if (!m) return ""
        let start = Math.max(0, m.index - 40)
        let end = Math.min(text.length, start + 140)
        // Start and end between words.
        if (start > 0) {
            const s = text.indexOf(" ", start)
            if (s !== -1 && s < m.index) start = s + 1
        }
        if (end < text.length) {
            const e = text.lastIndexOf(" ", end)
            if (e > m.index + m[0].length) end = e
        }
        const parts = text.slice(start, end).split(new RegExp(re.source, "giu")) // odd parts are the matches
        return (
            (start > 0 ? "… " : "") +
            parts.map((p, i) => (i % 2 ? `<mark>${escape_html(p)}</mark>` : escape_html(p))).join("") +
            (end < text.length ? " …" : "")
        )
    }

    const sync = () => {
        const { tags, q } = state()

        // Each tag link in the sidebar is highlighted when its tag is selected,
        // and clicking it adds the tag to, or removes it from, the current selection (keeping the search).
        for (const a of document.querySelectorAll("a[data-tag]")) {
            const tag = a.dataset.tag
            const active = tags.includes(tag)
            a.classList.toggle("active", active)
            a.href = filter_href(active ? tags.filter((t) => t !== tag) : [...tags, tag], q)
        }
        clear.hidden = tags.length === 0
        clear.querySelector("a").href = filter_href([], q)
        // Not while typing, which would e.g. drop a leading space.
        if (document.activeElement !== input) input.value = q

        // Search hits by url, with their rank (best first). null without a query, or if the index
        // couldn't load (the gallery then filters by tags only). While the index loads, show nothing.
        const searching = q.trim() !== ""
        const pending = searching && index === null && loading !== null
        const hits = searching && index ? new Map(index.search(q).map((hit, rank) => [hit.id, { ...hit, rank }])) : null

        let shown = 0
        for (const card of cards) {
            const card_tags = card.dataset.tags.split(",")
            const hit = hits?.get(card.dataset.url)
            const tags_ok = tags.length === 0 || tags.some((tag) => card_tags.includes(tag))
            card.hidden = pending || !tags_ok || (hits !== null && !hit)
            // The grid lays the cards out in this order.
            card.style.order = hit ? String(hit.rank) : ""
            const snip = card.querySelector(".pp-card-snippet")
            const doc = hit && docs_by_url[hit.id]
            // The match in the text or, failing that (e.g. only the title matched), in the description.
            snip.innerHTML = doc ? snippet(doc.text, hit.terms) || snippet(doc.description, hit.terms) : ""
            snip.hidden = snip.innerHTML === ""
            if (!card.hidden) shown++
        }
        gallery.toggleAttribute("aria-busy", pending)
        empty.hidden = pending || shown > 0
    }

    // Tag links filter the gallery in place instead of loading the page again.
    // Clicks with a modifier key (new tab, etc.) follow the link as usual.
    document.addEventListener("click", (e) => {
        const a = e.target.closest("a[data-tag], .pp-clear-tags a")
        if (!a || e.button !== 0 || e.metaKey || e.ctrlKey || e.shiftKey || e.altKey) return
        e.preventDefault()
        history.pushState(null, "", a.href)
        sync()
    })
    // Search as you type (replacing the URL, so typing doesn't fill the history).
    input.addEventListener("input", () => {
        history.replaceState(history.state, "", filter_href(state().tags, input.value))
        ensure_index()
        sync()
    })
    // Start loading the index before the first keystroke.
    input.addEventListener("focus", () => ensure_index())
    // Enter: the results are already showing. On narrow screens, close the sidebar so they can be seen.
    form.addEventListener("submit", (e) => {
        e.preventDefault()
        input.blur()
        document.querySelector("#pages-layout").classList.remove("pages_show_sidebar")
    })
    // Back/forward between tag selections.
    window.addEventListener("popstate", sync)

    if (state().q.trim()) ensure_index()
    sync()
}
