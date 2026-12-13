(() => { const d = document.getElementById("errata"); if (!d) return; const go = () => { if (location.hash === "#errata") d.open = true; }; go(); addEventListener("hashchange", go); })();
