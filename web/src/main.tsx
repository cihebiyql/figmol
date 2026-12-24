import React from 'react';
import { createRoot } from 'react-dom/client';
import './index.css';
import { StudioApp } from './components/StudioApp';
import { HeadlessHarness } from './headless/HeadlessHarness';

const isHeadless = new URLSearchParams(window.location.search).get('headless') === '1';

createRoot(document.getElementById('root')!).render(
  <React.StrictMode>{isHeadless ? <HeadlessHarness /> : <StudioApp />}</React.StrictMode>,
);
