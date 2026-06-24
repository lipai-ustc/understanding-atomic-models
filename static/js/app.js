/**
 * app.js - Main application entry point.
 *
 * Handles page switching, global state, toast notifications,
 * library status polling, and language switching.
 */

import { t, getLang, toggleLang, applyTranslations } from './i18n.js';

const App = {
    currentPage: 'analyze',

    async init() {
        // Apply saved language on startup
        applyTranslations();

        // Initialize both pages in parallel (each binds UI events first,
        // then initializes the 3D viewer asynchronously)
        await Promise.all([
            AnalyzePage.init(),
            GeneratePage.init(),
        ]);

        // Check library status
        this.pollLibraryStatus();

        // Handle window resize for viewers
        window.addEventListener('resize', () => {
            AnalyzePage.viewer?.handleResize();
            GeneratePage.viewer?.handleResize();
        });

        // Listen for language changes to refresh dynamic content
        window.addEventListener('lang-changed', (e) => {
            this.pollLibraryStatus();
        });
    },

    /**
     * Switch between pages.
     */
    switchPage(pageName) {
        this.currentPage = pageName;

        // Update nav tabs
        document.querySelectorAll('.nav-tab').forEach(tab => {
            tab.classList.toggle('active', tab.dataset.page === pageName);
        });

        // Show/hide pages
        document.querySelectorAll('.page').forEach(page => {
            page.classList.toggle('active', page.id === 'page-' + pageName);
        });

        // Trigger resize for the newly visible viewer
        setTimeout(() => {
            if (pageName === 'analyze') {
                AnalyzePage.viewer?.handleResize();
            } else {
                GeneratePage.viewer?.handleResize();
            }
        }, 50);
    },

    /**
     * Toggle language and update all UI text.
     */
    toggleLang() {
        toggleLang();
        applyTranslations();
    },

    /**
     * Show a toast notification.
     */
    showToast(message, type = 'info', duration = 4000) {
        const container = document.getElementById('toast-container');
        const toast = document.createElement('div');
        toast.className = 'toast toast-' + type;
        toast.textContent = message;
        container.appendChild(toast);

        setTimeout(() => {
            toast.style.opacity = '0';
            toast.style.transform = 'translateX(100%)';
            toast.style.transition = 'all 0.3s';
            setTimeout(() => toast.remove(), 300);
        }, duration);
    },

    /**
     * Poll library status from server.
     */
    async pollLibraryStatus() {
        const statusEl = document.getElementById('library-status');
        try {
            const res = await fetch('/api/library/compositions');
            const data = await res.json();
            statusEl.textContent = t('library_status') + ': ' + data.total + ' ' + t('library_structures');
            statusEl.style.color = '#22c55e';
        } catch (e) {
            statusEl.textContent = t('library_status') + ': ' + t('library_init');
            statusEl.style.color = '#f59e0b';
            // Retry after delay
            setTimeout(() => this.pollLibraryStatus(), 3000);
        }
    },
};

// ===== Initialize on DOM ready =====
document.addEventListener('DOMContentLoaded', () => {
    App.init();
});

window.App = App;
// Expose i18n helpers globally for inline usage
window.t = t;
window.getLang = getLang;
