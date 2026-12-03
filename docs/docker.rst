.. _docker:

Docker Image
----------------

The Docker image contains a working installation of Digger and its dependencies. The examples described in this documentation
are installed in the image at /digger/tests and can conveniently be run from the container.

The image is available in GitHub Container Registry at ``ghcr.io/williamdlees/digger``.
The ``latest`` tag is built from the main branch; ``stable`` is built when a GitHub release is published.

.. code-block:: bash

    # Pull the latest version
    $ docker pull ghcr.io/williamdlees/digger:latest
    
To use Digger from the command line, please use the following command in Linux/Mac/Windows:

.. code-block:: bash

    $ docker run ghcr.io/williamdlees/digger:latest digger --help
	

To run commands within the container, please use the following command in Linux/Mac:

.. code-block:: bash

    $ docker run -it -v $(pwd):/scratch ghcr.io/williamdlees/digger:latest bash

Or at the Windows command prompt:
	
.. code-block:: bat

    > docker run -it -v %cd%:/scratch ghcr.io/williamdlees/digger:latest bash

This will start a bash shell in the container, with the current directory mounted at /scratch. You can then run Digger commands as described in the documentation.

The publishing workflows use the repository's ``GITHUB_TOKEN`` with package write permission;
Docker Hub credentials are no longer required. A newly published GHCR package may need to be
made public in its package settings before it can be pulled without authentication.

