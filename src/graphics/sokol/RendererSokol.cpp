// Copyright © 2008-2026 Pioneer Developers. See AUTHORS.txt for details
// Licensed under the terms of the GPL v3. See licenses/GPL-3.txt

#include "RendererSokol.h"
#include "SDL_video.h"
#include "SDLWrappers.h"

#include "core/Log.h"

#include <SDL.h>

namespace Graphics {

	static bool CreateWindowAndContext(const char *name, const Graphics::Settings &vs, SDL_Window *&window, SDL_GLContext &context)
	{
		PROFILE_SCOPED()
		Uint32 winFlags = 0;

		winFlags |= SDL_WINDOW_VULKAN;

		winFlags |= (vs.hidden ? SDL_WINDOW_HIDDEN : SDL_WINDOW_SHOWN);
		if (!vs.hidden && vs.fullscreen) // TODO: support for borderless fullscreen and changing window size
			winFlags |= SDL_WINDOW_FULLSCREEN;

		if (vs.canBeResized)
			winFlags |= SDL_WINDOW_RESIZABLE;

		window = SDL_CreateWindow(name, SDL_WINDOWPOS_UNDEFINED, SDL_WINDOWPOS_UNDEFINED, vs.width, vs.height, winFlags);
		if (!window)
			return false;

		context = SDL_GL_CreateContext(window);
		if (!context) {
			SDL_DestroyWindow(window);
			window = nullptr;
			return false;
		}

		return true;
	}

	static Renderer *CreateRenderer(const Settings &vs)
	{
		PROFILE_SCOPED()
		assert(vs.rendererType == Graphics::RendererType::RENDERER_OPENGL_3x);

		const std::string name("Pioneer");
		SDL_Window *window = nullptr;
		SDL_GLContext glContext = nullptr;

		bool ok = CreateWindowAndContext(name.c_str(), vs, window, glContext);
		if (!ok) {
			Error("Failed to set video mode: %s", SDL_GetError());
			return nullptr;
		}

		SDLSurfacePtr surface = LoadSurfaceFromFile(vs.iconFile);
		if (surface)
			SDL_SetWindowIcon(window, surface.Get());

		SDL_SetWindowTitle(window, vs.title);
		SDL_ShowCursor(0);

		SDL_GL_SetSwapInterval((vs.vsync != 0) ? -1 : 0);

		//return new RendererOGL(window, vs, glContext);
		return new RendererSokol();
	}

	void RendererSokol::RegisterRenderer()
	{
		Graphics::RegisterRenderer(Graphics::RENDERER_SOKOL, CreateRenderer);
	}

} // namespace Graphics
