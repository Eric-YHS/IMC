/* global ace */
import { showConfirm, showAlert } from '../../modules/confirm.js';
import { setStickySize, setCallback as setStickyCallback } from '../../modules/sticky_fixed.js';
import { getLastElement } from '../../modules/utilities.js';
import { defaultMainclass, guessLanguage } from '../../modules/programming_languages.js';
import { sentryBreadcrumb } from '../../modules/sentry.js';
import '../../modules/modal.js';
import * as Tabs from '../../modules/tabs.js';
import initializeCopyButtons from '../../modules/attach-copy-buttons.js';
import * as ProblemFavouriteAPI from '../../modules/api/problem_favourite.js';

let editor = null;
function onThemePreferenceChange(e) {
    if (editor) {
        if (document.documentElement.classList.contains('theme_light')) {
            editor.setTheme('ace/theme/textmate');
        } else if (document.documentElement.classList.contains('theme_dark')) {
            editor.setTheme('ace/theme/tomorrow_night');
        } else if (e.matches) {
            editor.setTheme('ace/theme/tomorrow_night');
        } else {
            editor.setTheme('ace/theme/textmate');
        }
    }
}

if (document.querySelector('#editor')) {
    editor = ace.edit('editor');
    editor.setOptions({
        autoScrollEditorIntoView: true,
        copyWithEmptySelection: true,
    });
    editor.session.setMode('ace/mode/text');
    const mediaQuery = window.matchMedia('(prefers-color-scheme: dark)');
    mediaQuery.addEventListener('change', onThemePreferenceChange);
    onThemePreferenceChange(mediaQuery);

    const introBookmarkText = jQuery('#editor-bookmark-label').data('intro-text');
    jQuery('#editor-bookmark-label').data('editor-text', introBookmarkText);
    jQuery('#editor-bookmark-label').text(introBookmarkText);

    setStickyCallback(() => { editor.resize(); });
}

let storage = null;
try {
    storage = window.localStorage;
} catch { /* Ignore errors */ }

const initDataset = document.querySelector('#editor-container').dataset;
const { problemName } = initDataset;
const { submitUrl } = initDataset;
const maySubmit = initDataset.maySubmit === 'true';
const { sourcelim } = initDataset;
const isEditResubmit = 'editResubmit' in initDataset;
const editResubmit = isEditResubmit ? initDataset.editResubmit : undefined;
const isChallenge = 'isChallenge' in initDataset;
const challengeShortName = isChallenge ? initDataset.challengeShortName : undefined;

const storageItem = isChallenge ? 'kattis_challenge_task' : `kattis_task_${problemName}`;

const mainclassContainer = document.querySelector('#mainclass-container');

let autoUpdateMainclass = true;
let currentEditContainerActive = '';

const language = {
    defaultExtension: 'txt',
    mode: 'text',
    value: '',
    defaultCode: '',
    defaultName: 'untitled',
};
let files = [];
let currentSelectedId = 0;

const languageSelect = document.querySelector('#editor_languages_list');
const extensionLanguages = JSON.parse(languageSelect?.dataset?.extensionLanguages ?? '{}');

const dragEditorZone = document.querySelector('#editor-container');
let dropZone = document.querySelector('body');

function showEditorContainer(id) {
    sentryBreadcrumb({ message: 'showEditorContainer()', data: { id } });
    const editorContainers = document.querySelectorAll('.editor-container-content');
    for (const container of editorContainers) {
        if (container.id && container.id === id) {
            if (container.classList.contains('is-hidden')) {
                container.classList.remove('is-hidden');
                currentEditContainerActive = id;
            }

            if (id === 'editor-container-editor') {
                createEditorFileEvents();
            }
        } else {
            container.classList.add('is-hidden');
        }
    }

    setStickySize();
}

function loadSubmission({ allowLocalStorage = true } = {}) {
    // Get the saved files from the local storage if available and ask if the user would like to use them
    let oldFilesString = null;
    try {
        oldFilesString = storage.getItem(storageItem);
    } catch { /* Ignore errors */ }

    let oldFiles = JSON.parse(oldFilesString);
    if (isChallenge && oldFiles?.challenge && oldFiles.challenge !== challengeShortName) {
        try {
            storage.removeItem(storageItem);
        } catch { /* Ignore errors */ }
        oldFiles = null;
    }

    if ("initializeFromUrl" in initDataset) {
        initFromSubmission(initDataset.initializeFromUrl);
    } else if (allowLocalStorage && oldFiles != null && oldFiles.files.length > 0 && maySubmit) {
        showConfirm(
            "Continue",
            "You have old files for this task. Would you like to use them?",
            () => {
                // oldFiles.mainclass may not exist, but undefined is handled by initFromFiles
                initFromFiles(oldFiles.files, oldFiles.language.value, oldFiles.mainclass);
            },
            null,
            { confirmTitle: "Continue" },
        );
    } else {
        showEditorContainer("editor-container-intro");
    }
}

const isTutorial = document.querySelector('#tutorial') !== null;
loadSubmission({ allowLocalStorage: !isTutorial });

function updateMainclass() {
    if (autoUpdateMainclass) {
        mainclassContainer.querySelector('#mainclass').value = defaultMainclass(language.value, files);
    }
}

// Changes the editor mode and saves the language options such as default extension, default name and default code
function setLanguage(newLanguage) {
    sentryBreadcrumb({ message: 'setLanguage', data: { newLanguage, oldLanguage: language } });
    const option = languageSelect.querySelector(`option[value="${newLanguage}"]`);
    if (!option) return;

    const entryPointName = option.dataset.entryPointName ?? 'None';

    if (entryPointName !== 'None') {
        mainclassContainer.classList.remove('is-hidden');
        let label;
        switch (entryPointName) {
        case 'Mainfile': label = 'Entry point:'; break;
        case 'Mainclass': label = 'Mainclass:'; break;
        default: label = `${entryPointName}:`; break;
        }
        jQuery('.mainclass-label').text(label);
        autoUpdateMainclass = true;
    } else {
        mainclassContainer.classList.add('is-hidden');
        autoUpdateMainclass = false;
    }

    jQuery('#editor-bookmark-label').data('editor-text', newLanguage);
    jQuery('#editor-bookmark-label').text(newLanguage);

    language.mode = option.dataset.aceMode;
    language.defaultExtension = option.dataset.defaultExtension ?? '';
    language.defaultName = option.dataset.defaultName ?? '';
    language.defaultCode = option.dataset.defaultCode ?? '';
    language.value = newLanguage;

    if (language.mode) {
        editor.session.setMode(`ace/mode/${language.mode}`);
    }

    jQuery(languageSelect).val(newLanguage);
    jQuery(languageSelect).trigger('change');

    if (files.length) {
        updateMainclass();
    }
    save();
}

function startCoding(e) {
    e.preventDefault();
    const target = e.currentTarget;
    const select = target.closest('.editor-container-content').querySelector('#intro_language_select');
    const { value } = select;
    if (value) {
        removeAllFiles();
        setLanguage(value);
        addPage();
        showEditorContainer('editor-container-editor');
    } else {
        showAlert('Language', 'Please pick a language.', null, { confirmTitle: 'OK' });
    }
}

function toggleTab(tabIdToOpen) {
    if (!Tabs.toggle(tabIdToOpen)) return;

    const label = jQuery("#editor-bookmark-label");
    if (tabIdToOpen === 'edit-and-submit-tab') {
        label.text(label.data('editor-text'));
    } else {
        const tabToOpen = document.getElementById(tabIdToOpen);
        label.text(tabToOpen.dataset.bookmarkLabel);
    }

    setStickySize();
}

function initFromFiles(newFiles, newLanguage, newMainclass) {
    sentryBreadcrumb({ message: 'initFromFiles()', data: { newLanguage, newMainclass } });
    removeAllFiles();
    setLanguage(newLanguage);
    for (const file of newFiles) {
        addPage(file.filename, file.code);
    }

    if (newMainclass) {
        mainclassContainer.querySelector('#mainclass').value = newMainclass;
        autoUpdateMainclass = false;
    }

    save();

    showEditorContainer('editor-container-editor');
    toggleTab('edit-and-submit-tab');
}

// from https:// stackoverflow.com/questions/30106476/using-javascripts-atob-to-decode-base64-doesnt-properly-decode-utf-8-strings
function b64DecodeUTF8(str) {
    return decodeURIComponent(atob(str).split('').map((c) => `%${(`00${c.charCodeAt(0).toString(16)}`).slice(-2)}`).join(''));
}

async function initFromSubmission(url) {
    let response;
    try {
        response = await fetch(url, {
            method: 'GET',
            mode: 'same-origin',
            cache: 'no-cache',
            credentials: 'same-origin',
            headers: {
                'Content-Type': 'application/json',
            },
        });
    } catch (error) {
        alert(error);
        return;
    }

    const data = await response.json();
    const { language } = data;
    const { mainclass } = data;
    const files = data.files.map((f) => ({
        filename: f.filename,
        code: b64DecodeUTF8(f.data),
    }));
    initFromFiles(files, language, mainclass);
}

// The function that is called when selecting a new language
function setEditorModeEvent(e) {
    const { target } = e;
    const { value } = target;

    if (value === null) {
        return;
    }

    if (value === language.value) {
        return;
    }

    showConfirm(
        "Change language",
        "Changing the language will change the compiler used to judge your submission. Please rename files to have the correct file suffixes for your new language. Are you sure?",
        () => setLanguage(value),
        () => {
            jQuery(languageSelect).val(language.value);
            jQuery(languageSelect).trigger('change');
        },
        { confirmTitle: "Change language", theme: "danger" },
    );
}

function createSession(code) {
    return ace.createEditSession(code, `ace/mode/${language.mode}`);
}

function getUniqueFileName(value, alertUser = true) {
    let exists = files.filter((file) => file.filename === value);

    if (exists.length === 0) {
        return value;
    }

    if (alertUser) {
        alert('The name already exists.');
    }

    const filenameParts = value.split('.');
    const idx = filenameParts.length === 1 ? 0 : filenameParts.length - 2;
    const originalFilenamePart = filenameParts[idx];
    let newName = '';

    for (let i = 2; exists.length > 0; ++i) {
        filenameParts[idx] = `${originalFilenamePart}${i}`;
        newName = filenameParts.join('.');
        exists = files.filter((file) => file.filename === newName);
    }

    return newName;
}

// Adds a new file
function addPage(newFilename = null, newData = null) {
    const template = document.querySelector('#editor-file_template');
    if (template != null) {
        template.parentElement.append(template.content.cloneNode(true));

        const insertedElement = getLastElement('.editor-top-input', template.parentElement);
        const input = insertedElement.querySelector('.editor-top-input-field');
        if (input != null) {
            const id = Math.max(-1, ...files.map((f) => f.id)) + 1;
            input.dataset.id = id;

            const filename = getUniqueFileName(
                newFilename || `${language.defaultName}.${language.defaultExtension}`,
                false, // alertUser
            );
            const code = newData || language.defaultCode;

            files.push({
                filename,
                code,
                id,
                session: createSession(code),
            });

            input.textContent = filename;
            input.dataset.pageId = id;

            changePage(id, input);
        }

        updateMainclass();
    }
}

function changeSession(session) {
    editor.setSession(session);
    editor.session.setMode(`ace/mode/${language.mode}`);
    editor.session.on('change', onEditorChange);
}

function getFileById(id) {
    return files.find((f) => f != null && f.id === id);
}

function getFileIndex(id) {
    return files.findIndex((f) => f != null && f.id === id);
}

function changePage(_id, pageButton) {
    const id = _id;
    const file = getFileById(id);
    if (file != null) {
        currentSelectedId = file.id;

        changeSession(file.session);
        resetCurrentPageHighlight();
        pageButton.closest('.editor-top-input').classList.add('is-editor-top-input-active');
    }
}

function changePageEvent(e) {
    const target = e.currentTarget.querySelector('.editor-top-input-field');
    const buttonId = target.dataset.pageId;
    const id = Number(buttonId);
    if (buttonId !== null && currentSelectedId !== id) {
        changePage(id, e.target);
        e.target.blur();
    }
}

// Remove the current graphical page selection indicator
function resetCurrentPageHighlight() {
    const currentlySelected = document.querySelector('.is-editor-top-input-active');
    if (currentlySelected != null) {
        currentlySelected.classList.remove('is-editor-top-input-active');
    }
}

function onEditorChange() {
    updateFile({ code: editor.session.getValue() });
}

function setFileName(filenameElement, newFilename, { noSelect = false } = {}) {
    const file = getFileById(currentSelectedId);

    const selection = window.getSelection();
    const selectionStart = selection.anchorOffset;

    if (newFilename === file.filename) {
        return; // E.g., if the user replaces a char with the same char.
    }

    const validatedName = getUniqueFileName(newFilename) || 'no_name';
    filenameElement.innerText = validatedName;

    if (!noSelect) {
        // Set the cursor at the position it was before the text was altered above
        const range = document.createRange();
        range.setStart(filenameElement.firstChild, selectionStart);
        range.setEnd(filenameElement.firstChild, selectionStart);
        window.getSelection().removeAllRanges();
        window.getSelection().addRange(range);
    } else {
        window.getSelection().removeAllRanges();
    }

    updateFile({ filename: validatedName });
    updateMainclass();
}

function updateFile(args) {
    const file = getFileById(currentSelectedId);
    if (file != null) {
        const newFile = { ...file, ...args };
        const fileIndex = getFileIndex(currentSelectedId);
        files[fileIndex] = newFile;
        save();
        updateMainclass();
    }
}

function save() {
    // New array in order to make it a new array/object
    const saveFiles = [];
    for (const file of files) {
        if (file === null) continue;
        const code = file.session.getValue();
        if (!code.length) continue;
        saveFiles.push({
            ...file,
            code,
            session: null,
        });
    }

    if (!saveFiles.length) {
        storage.removeItem(storageItem);
        return;
    }

    const toSave = {
        files: saveFiles,
        language,
    };
    if (isChallenge) {
        toSave.challenge = challengeShortName;
    }
    if (!autoUpdateMainclass) {
        toSave.mainclass = document.querySelector('#mainclass').value;
    }

    try {
        storage.setItem(storageItem, JSON.stringify(toSave));
    } catch { /* Ignore errors */ }
}

function removeFileEvent(e) {
    const input = e.currentTarget.closest('.editor-top-input').querySelector('.editor-top-input-field');
    if (!input) return;

    const pageId = input.dataset.pageId;
    if (!pageId) return;
    const id = Number(pageId);

    const file = getFileById(id);
    if (!file) return;

    // No confirm dialog when file is empty
    if (!file.code.length) {
        removeFile(id);
    } else {
        showConfirm(
            'Delete file',
            `Are you sure you want to remove the file ${file.filename}? This cannot be undone.`,
            () => removeFile(id),
            null,
            { confirmTitle: 'Continue', theme: 'danger' },
        );
    }
}

function removeFile(id) {
    const index = files.findIndex((f) => f != null && f.id === id);
    if (files[index] != null && files.length > 0) {
        files.splice(index, 1);
        save();
        const pagesParent = document.querySelector('.editor-top-pages');
        if (pagesParent != null) {
            const input = pagesParent.querySelector(`.editor-top-input-field[data-page-id='${id}']`);
            if (input != null) {
                const firstWithContent = files.find((f) => f != null);
                if (currentSelectedId === id) {
                    if (firstWithContent === undefined) {
                        const introBookmarkText = jQuery('#editor-bookmark-label').data('intro-text');
                        jQuery('#editor-bookmark-label').data('editor-text', introBookmarkText);
                        jQuery('#editor-bookmark-label').text(introBookmarkText);
                        showEditorContainer('editor-container-intro');
                    } else {
                        const firstId = firstWithContent.id || 0;
                        const newInput = document.querySelector(`.editor-top-input-field[data-page-id='${firstId}']`);
                        changePage(firstId, newInput);
                        updateMainclass();
                    }
                }
                input.closest('.editor-top-input').remove();
            }
        }
    }
}

function removeAllFiles() {
    for (const file of files) {
        if (file != null) {
            const input = document.querySelector(`.editor-top-input-field[data-page-id='${file.id}']`);
            if (input != null) {
                input.closest('.editor-top-input').remove();
            }
        }
    }

    files = [];
    autoUpdateMainclass = true;
}

function onFileUpload(e) {
    if (this.files.length === 0) {
        return;
    }

    handleFiles(this.files);
    e.target.value = '';
}

// Handles file uploads both by dropping and by uploading via a button
function handleFiles(files) {
    const promises = [];

    for (const file of files) {
        const filePromise = new Promise((resolve) => {
            const reader = new FileReader();
            reader.readAsArrayBuffer(file);
            reader.onload = () => resolve({
                content: reader.result,
                meta: file,
            });
        });
        promises.push(filePromise);
    }

    Promise.all(promises).then((fileContents) => {
        if (currentEditContainerActive === 'editor-container-editor') {
            createPageFromFileContent(fileContents);
        } else {
            removeAllFiles();

            const fileData = createPageFromFileContent(fileContents);
            if (fileData && Array.isArray(fileData)) {
                const guessedLanguage = guessLanguage(extensionLanguages, fileData);
                if (!guessedLanguage.length) {
                    setLanguage(''); // Make sure no language is selected, as this would result in a broken UI
                    alert('Unable to guess language from the files you uploaded. Please manually select a language.');
                } else if (guessedLanguage.length === 1) {
                    setLanguage(guessedLanguage[0]);
                } else {
                    const selectedLanguage = document.querySelector('#intro_language_select').value;
                    if (guessedLanguage.includes(selectedLanguage)) {
                        setLanguage(selectedLanguage);
                    } else {
                        setLanguage(guessedLanguage[0]);
                    }
                }
            }
            showEditorContainer('editor-container-editor');
        }
    });
}

function totalFileSize(files) {
    return files.reduce((partialSum, file) => partialSum + file.code.length + file.filename.length, 0);
}

async function submitCode() {
    const submitButton = document.querySelector('#submit_code_button');
    const filesToSend = [];
    const mainclass = document.querySelector('#mainclass').value;

    submitButton.disabled = true;

    if (files) {
        for (const file of files) {
            filesToSend.push({
                ...file,
                session: null,
            });
        }

        if (totalFileSize(filesToSend) > sourcelim) {
            showAlert('Error', `Your code is too large (${totalFileSize(filesToSend)} bytes). The limit is ${sourcelim} bytes. Could not submit.`, null, {
                confirmTitle: 'Close',
                theme: 'neutral',
            });
            submitButton.disabled = false;
            return;
        }
    }

    /**
     * filesToSend array example:
     * [{
     *  filename: index.js, code: "// Code here", id: 1, session: null
     * }]
     */
    const submitObj = {
        files: filesToSend,
        language: language.value,
        mainclass,
        problem: problemName,
    };
    if (isEditResubmit) {
        submitObj.editresubmit = editResubmit;
    }

    let response;
    try {
        response = await fetch(submitUrl, {
            method: 'POST',
            mode: 'same-origin',
            cache: 'no-cache',
            credentials: 'same-origin',
            headers: {
                'Content-Type': 'application/json',
                'Accept': 'application/json',
            },
            body: JSON.stringify(submitObj),
        });
    } catch (error) {
        alert(error);
        submitButton.disabled = false;
        return;
    }
    sentryBreadcrumb({ message: 'submitCode() fetch response', data: { status: response.status } });

    const body = await response.text();
    sentryBreadcrumb({ message: 'submitCode() fetch body', data: { body } });
    const data = JSON.parse(body);

    if (data.success) {
        try {
            storage.removeItem(storageItem);
        } catch { /* Ignore errors */ }
        document.location = data.success_url;
    } else {
        alert(`Error:\n${data.error_messages.join('\n')}`);
        submitButton.disabled = false;
    }
}

function decodeUtf8WarnOnError(file) {
    try {
        return new TextDecoder('utf-8', { fatal: true }).decode(file.content);
    } catch (error) {
        alert(`Warning: file ${file.meta.name} did not decode cleanly as utf-8. We'll do our best, but this may change its data and size`);
        return new TextDecoder('utf-8').decode(file.content);
    }
}

function createPageFromFileContent(fileContents) {
    for (const file of fileContents) {
        addPage(file.meta.name, decodeUtf8WarnOnError(file));
        save();
    }
    return files;
}

// When dropping files on the page
function onFileDrop(e) {
    if (document.getElementById('edit-and-submit-tab').classList.contains('is-hidden')) {
        return;
    }

    e.preventDefault();
    e.stopPropagation();

    // Activate pointer events, the dragging is done.
    dropZone.classList.remove('is-dragging-in-progress');

    const highlight = dropZone.querySelector('.editor-drag_highlight');
    if (!highlight.classList.contains('is-hidden')) {
        highlight.classList.add('is-hidden');
    }
    if (highlight.classList.contains('editor-drag_highlight-intense')) {
        highlight.classList.remove('editor-drag_highlight-intense');
    }

    const dt = e.dataTransfer;
    const { files } = dt;

    handleFiles(files);
}

// When dragging and leaving the page
function onFileDragLeave(e) {
    e.preventDefault();
    e.stopPropagation();

    // If the current target is the body, it means the leave event is from the body and not a child element. Allow pointer events again. Otherwise flickering would occur.
    if (e.target === dropZone) {
        dropZone.classList.remove('is-dragging-in-progress');
    }

    const highlight = dropZone.querySelector('.editor-drag_highlight');
    if (!highlight.classList.contains('is-hidden')) {
        highlight.classList.add('is-hidden');
    }
    if (highlight.classList.contains('editor-drag_highlight-intense')) {
        highlight.classList.remove('editor-drag_highlight-intense');
    }
}

// When dragging files over the page
function onFileDragOver(e) {
    if (document.getElementById('edit-and-submit-tab').classList.contains('is-hidden')) {
        return;
    }

    e.preventDefault();
    e.stopPropagation();

    // A class that disable pointer events for all elements. Prevents flickering.
    dropZone.classList.add('is-dragging-in-progress');

    const highlight = dropZone.querySelector('.editor-drag_highlight');
    if (highlight.classList.contains('is-hidden')) {
        highlight.classList.remove('is-hidden');
    }
}

// When dragging over the editor
function onFileEditorDragOver(e) {
    e.preventDefault();
    e.stopPropagation();

    const highlight = document.querySelector('.editor-drag_highlight');
    if (!highlight.classList.contains('editor-drag_highlight-intense')) {
        highlight.classList.add('editor-drag_highlight-intense');
    }
}

// Called when dragging and leaving the editor
function onFileEditorDragLeave(e) {
    e.preventDefault();
    e.stopPropagation();

    // Remove the intense highlight
    const highlight = dropZone.querySelector('.editor-drag_highlight');
    if (highlight.classList.contains('editor-drag_highlight-intense')) {
        highlight.classList.remove('editor-drag_highlight-intense');
    }

    // If clientX and clientY is 0 it means the user is not hovering over the browser. Disable the overlay and allow pointer events again.
    if (e.clientX === 0 && e.clientY === 0) {
        dropZone.classList.remove('is-dragging-in-progress');
        if (!highlight.classList.contains('is-hidden')) {
            highlight.classList.add('is-hidden');
        }
    }
}

function createEditorFileEvents() {
    const fileUpload = document.querySelector('.editor-top-upload-input');
    if (fileUpload != null) {
        fileUpload.addEventListener('change', onFileUpload);
    }

    // Allow pointer events on the first layer of the editor, in order to capture dragging there and chaning the overlay.
    dragEditorZone.classList.add('is-dragging-unnaffected');

    dropZone = document.querySelector('body');

    if (dropZone != null) {
        dropZone.addEventListener('drop', onFileDrop);
        dropZone.addEventListener('dragleave', onFileDragLeave);
        dropZone.addEventListener('dragover', onFileDragOver);
        dropZone.addEventListener('dragenter', onFileDragOver);
        dragEditorZone.addEventListener('dragover', onFileEditorDragOver);
        dragEditorZone.addEventListener('dragleave', onFileEditorDragLeave);
    }
}

function initSubmit() {
    const fileUpload = document.querySelector('.upload_files_button-input');
    if (fileUpload != null) {
        fileUpload.addEventListener('change', onFileUpload);
    }

    // Allow pointer events on the first layer of the editor, in order to capture dragging there and chaning the overlay.
    dragEditorZone.classList.add('is-dragging-unnaffected');

    dropZone = document.querySelector('#editor-container-intro');

    if (dropZone != null) {
        dropZone.addEventListener('drop', onFileDrop);
        dropZone.addEventListener('dragleave', onFileDragLeave);
        dropZone.addEventListener('dragover', onFileDragOver);
        dropZone.addEventListener('dragenter', onFileDragOver);
        // dragEditorZone.addEventListener("dragover", onFileEditorDragOver);
        // dragEditorZone.addEventListener("dragleave", onFileEditorDragLeave);
    }

    const submitButton = document.querySelector('#submit_code_button');
    if (submitButton) {
        submitButton.onclick = submitCode;
        submitButton.disabled = false;
    }
}

function initTabs() {
    const tabButtons = document.getElementsByClassName('tab-nav-js');
    for (const button of tabButtons) {
        button.addEventListener("click", () => {
            toggleTab(button.dataset.tabIdToOpen);
        });
    }
    const tabSelectMobile = document.getElementsByClassName('tab-select-js');
    for (const select of tabSelectMobile) {
        select.addEventListener("change", ({ target }) => {
            toggleTab(target.value);
        });
    }
}

function initChallengeTimer() {
    const challengeTimer = document.querySelector('.timer[data-timer-name="challenge"]');
    const challengeFinishedModal = document.getElementById('modal-challenge-finished');
    if (challengeTimer && challengeFinishedModal) {
        const observer = new MutationObserver((mutationList, observer) => {
            for (const mutation of mutationList) {
                if (mutation.type === 'attributes'
                    && mutation.attributeName === 'data-finished'
                    && mutation.target.dataset.finished === 'finished'
                ) {
                    challengeFinishedModal.classList.remove('is-hidden');
                    observer.disconnect();
                }
            }
        });

        observer.observe(challengeTimer, { attributes: true });
    }
}

function initFavouriteBtn() {
    const favouriteBtn = document.querySelector('#favourite-btn')
    if (favouriteBtn) {
        favouriteBtn.addEventListener('click', () => {
            favouriteBtn.classList.toggle('favourited-problem');
            const authorApiId = favouriteBtn.dataset.authorApiId;
            const isFavourite = favouriteBtn.classList.contains('favourited-problem');
            const csrfToken = document.querySelector('#editor-container').dataset.csrfToken;
            ProblemFavouriteAPI.setFavourite(problemName, authorApiId, isFavourite, csrfToken);
        });
    }
}

// pageshow is called, e.g., when naviagting using the back button
window.addEventListener('pageshow', () => {
    if (maySubmit) {
        const submitButton = document.querySelector('#submit_code_button');
        if (submitButton) {
            submitButton.disabled = false;
        }
    }
});

function init() {
    initTabs();
    initChallengeTimer();
    initFavouriteBtn();

    if (!maySubmit) {
        return;
    }

    jQuery('#editor_languages_list').on('change', (e) => {
        setEditorModeEvent(e);
    });

    jQuery('#editor-add_page-button').on('click', (e) => {
        e.preventDefault();
        addPage();
    });

    jQuery(document).on('click', '.editor-top-input', (e) => {
        e.preventDefault();
        changePageEvent(e);
    });

    jQuery(document).on('click', '.editor-top-input-remove', (e) => {
        e.preventDefault();
        e.stopPropagation();
        removeFileEvent(e);
    });

    jQuery(document).on('input', '.editor-top-input-field', (e) => {
        e.preventDefault();
        setFileName(e.target, e.target.textContent);
    });

    jQuery(document).on('input', '#mainclass', () => {
        autoUpdateMainclass = false;
        save();
    });

    jQuery(document).on('keydown', '.editor-top-input-field', (e) => {
        if (e.keyCode === 13) {
            e.preventDefault();
            return false;
        }
    });

    const startCodingButton = document.querySelector('#start_coding_button');
    if (startCodingButton) startCodingButton.addEventListener('click', startCoding);

    document.querySelector('#editor')?.addEventListener('KattisTutorialSetFileName', (event) => {
        setFileName(event.detail.fileInput, event.detail.fileName, { noSelect: true });
    });

    const javascriptTranslations = JSON.parse(document.querySelector('#javascript-translations').textContent);
    initializeCopyButtons(javascriptTranslations.copy_msg);

    initSubmit();
}

init();

