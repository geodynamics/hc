This container hosts a built version of HC, compiled with GMT 6 from
the Ubuntu packages (see the Dockerfile and the main README.md).

docker run -it --rm -v $HOME/hc:/home/hc_user/work geodynamics/hc

This command will start the HC docker image and give you terminal access. Any changes made in the /home/hc_user/work directory will be reflected on the host machine at home/hc.
